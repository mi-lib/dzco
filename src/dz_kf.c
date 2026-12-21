/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf - Kalman filters
 */

#include <dzco/dz_kf.h>

/* symmetrize a square matrix by averaging the pairs of the off-diagonal components. */
static void _dzKFSymmetrize(zMat m)
{
  int i, j;
  double v;

  for( i=0; i<zMatRowSizeNC(m); i++ )
    for( j=i+1; j<zMatColSizeNC(m); j++ ){
      v = 0.5 * ( zMatElemNC(m,i,j) + zMatElemNC(m,j,i) );
      zMatSetElemNC( m, i, j, v );
      zMatSetElemNC( m, j, i, v );
    }
}

/* initialize the common data of Kalman filters. */
dzKFData *dzKFDataInit(dzKFData *data)
{
  data->x = NULL;
  data->p = data->q = data->r = data->p0 = data->k = NULL;
  data->e = data->_b = data->_kr = NULL;
  data->s = NULL;
  data->nis = 0;
  data->gate = HUGE_VAL;
  data->_ph = data->_l = data->_m = data->_t = data->_krm = NULL;
  data->mask = NULL;
  data->_index = data->_sel = NULL;
  return data;
}

/* allocate the common data of Kalman filters. */
bool dzKFDataAlloc(dzKFData *data, int dim, int meassize)
{
  int i;

  dzKFDataInit( data );
  if( dim <= 0 || meassize <= 0 ){
    ZRUNERROR( DZ_ERR_KF_INVALID_SIZE, dim, meassize );
    return false;
  }
  data->x = zVecAlloc( dim );
  data->p = zMatAllocSqr( dim );
  data->q = zMatAllocSqr( dim );
  data->r = zMatAllocSqr( meassize );
  data->p0 = zMatAllocSqr( dim );
  data->k = zMatAlloc( dim, meassize );
  data->e = zVecAlloc( meassize );
  data->_ph = zMatAlloc( dim, meassize );
  data->s = zMatAllocSqr( meassize );
  data->_l = zMatAllocSqr( meassize );
  data->mask = zAlloc( bool, meassize );
  data->_index = zIndexCreate( meassize );
  data->_sel = zIndexCreate( meassize );
  data->_b = zVecAlloc( meassize );
  data->_kr = zVecAlloc( meassize );
  data->_m = zMatAllocSqr( dim );
  data->_t = zMatAllocSqr( dim );
  data->_krm = zMatAlloc( dim, meassize );
  if( !data->x || !data->p || !data->q || !data->r || !data->p0 || !data->k ||
      !data->e || !data->_ph || !data->s || !data->_l || !data->mask || !data->_index || !data->_sel || !data->_b || !data->_kr ||
      !data->_m || !data->_t || !data->_krm ){
    dzKFDataDestroy( data );
    return false;
  }
  zMatIdentNC( data->p0 );
  zMatIdentNC( data->r );
  for( i=0; i<meassize; i++ ) data->mask[i] = true;
  dzKFDataReset( data );
  return true;
}

/* destroy the common data of Kalman filters. */
void dzKFDataDestroy(dzKFData *data)
{
  zVecFreeAtOnce( 4, data->x, data->e, data->_b, data->_kr );
  zMatFreeAtOnce( 11, data->p, data->q, data->r, data->p0, data->k,
    data->_ph, data->s, data->_l, data->_m, data->_t, data->_krm );
  zFree( data->mask );
  zIndexFree( data->_index );
  zIndexFree( data->_sel );
  dzKFDataInit( data );
}

/* reset the estimate of the common data of Kalman filters. */
void dzKFDataReset(dzKFData *data)
{
  zVecZero( data->x );
  zMatCopyNC( data->p0, data->p );
}

/* reset the sizes of the vectors and matrices for the measurement to the full measurement size. */
void _dzKFDataResetSize(dzKFData *data)
{
  zVecResetSize( data->e );
  zMatResetSize( data->s );
  zMatResetSize( data->k );
  zMatResetSize( data->_ph );
  zMatResetSize( data->_l );
  zArrayResetSize( data->_index );
  zVecResetSize( data->_b );
  zVecResetSize( data->_kr );
  zMatResetSize( data->_krm );
}

/* select the components of the measurement enabled by the mask. The innovation e, its covariance S and
 * Pxy, which are computed for the full measurement, are packed for the selected components, and the
 * vectors and matrices for the measurement are resized to the number of the selected components, which
 * is returned. Since the column capacity of a matrix is the stride of the rows, the packing never
 * overwrites a component before it is moved. */
static int _dzKFDataSelect(dzKFData *data)
{
  int m = 0, i, j;

  for( j=0; j<zIndexSizeNC(data->_sel); j++ )
    if( data->mask[j] ) zIndexSetElemNC( data->_sel, m++, j );
  if( m == zIndexSizeNC(data->_sel) ) return m; /* all the components are selected */
  for( j=0; j<m; j++ )
    zVecSetElemNC( data->e, j, zVecElemNC(data->e,zIndexElemNC(data->_sel,j)) );
  for( i=0; i<m; i++ )
    for( j=0; j<m; j++ )
      zMatSetElemNC( data->s, i, j, zMatElemNC(data->s,zIndexElemNC(data->_sel,i),zIndexElemNC(data->_sel,j)) );
  for( i=0; i<zMatRowSizeNC(data->_ph); i++ )
    for( j=0; j<m; j++ )
      zMatSetElemNC( data->_ph, i, j, zMatElemNC(data->_ph,i,zIndexElemNC(data->_sel,j)) );
  zVecSetSizeNC( data->e, m );
  zMatSetSizeNC( data->s, m, m );
  zMatSetColSizeNC( data->k, m );
  zMatSetColSizeNC( data->_ph, m );
  zMatSetSizeNC( data->_l, m, m );
  zIndexSetSize( data->_index, m );
  zVecSetSizeNC( data->_b, m );
  zVecSetSizeNC( data->_kr, m );
  zMatSetColSizeNC( data->_krm, m );
  return m;
}

/* compute the Kalman gain K = Pxy S^-1, where the innovation e, Pxy and S are already stored in e, _ph
 * and s, respectively. The normalized innovation squared e^T S^-1 e is computed beforehand, and the
 * measurement is rejected if it exceeds the gate. */
static bool _dzKFDataGain(dzKFData *data)
{
  int i;

  _dzKFSymmetrize( data->s );
  if( zMatDecompCholesky( data->s, data->_l, data->_index ) < zMatRowSizeNC(data->s) ){
    data->nis = -1;
    ZRUNERROR( DZ_ERR_KF_INNOVCOV_NOT_PD );
    return false;
  }
  if( !zLESolveCholesky( data->_l, data->e, data->_b, data->_index ) ){
    data->nis = -1;
    return false;
  }
  if( ( data->nis = zVecInnerProd( data->e, data->_b ) ) > data->gate ) return false;
  /* since S is symmetric, the i-th row of K is S^-1 times the i-th row of Pxy. */
  for( i=0; i<zMatRowSizeNC(data->k); i++ ){
    zMatGetRowNC( data->_ph, i, data->_b );
    if( !zLESolveCholesky( data->_l, data->_b, data->_kr, data->_index ) ) return false;
    zMatPutRowNC( data->k, i, data->_kr );
  }
  return true;
}

/* add K e to the state estimate. */
static void _dzKFDataCorrectState(dzKFData *data)
{
  int i;

  for( i=0; i<zVecSizeNC(data->x); i++ )
    zVecElemNC(data->x,i) += zRawVecInnerProd( zMatRowBufNC(data->k,i), zVecBufNC(data->e), zVecSizeNC(data->e) );
}

/* correct the estimate with a measurement. */
bool dzKFDataCorrect(dzKFData *data, const zVec y, const zVec yhat, const zMat h)
{
  int m, i, j, l;
  double v;

  _dzKFDataResetSize( data );
  zVecSubNC( y, yhat, data->e ); /* innovation */
  zMulMatMatTNC( data->p, h, data->_ph ); /* P H^T */
  zMulMatMatNC( h, data->_ph, data->s );
  zMatAddNCDRC( data->s, data->r ); /* S = H P H^T + R */
  if( ( m = _dzKFDataSelect( data ) ) == 0 ){ /* no measurement */
    data->nis = 0;
    return true;
  }
  if( !_dzKFDataGain( data ) ) return false;
  _dzKFDataCorrectState( data );
  /* Joseph's form P <- ( I - K H ) P ( I - K H )^T + K R K^T for the selected rows of H and R */
  for( i=0; i<zMatRowSizeNC(data->_m); i++ )
    for( l=0; l<zMatColSizeNC(data->_m); l++ ){
      for( v=0, j=0; j<m; j++ )
        v -= zMatElemNC(data->k,i,j) * zMatElemNC(h,zIndexElemNC(data->_sel,j),l);
      zMatSetElemNC( data->_m, i, l, i == l ? 1 + v : v );
    }
  zMulMatMatNC( data->_m, data->p, data->_t );
  zMulMatMatTNC( data->_t, data->_m, data->p );
  for( i=0; i<zMatRowSizeNC(data->_krm); i++ )
    for( l=0; l<m; l++ ){
      for( v=0, j=0; j<m; j++ )
        v += zMatElemNC(data->k,i,j) * zMatElemNC(data->r,zIndexElemNC(data->_sel,j),zIndexElemNC(data->_sel,l));
      zMatSetElemNC( data->_krm, i, l, v );
    }
  zMulMatMatTNC( data->_krm, data->k, data->_t );
  zMatAddNCDRC( data->p, data->_t );
  _dzKFSymmetrize( data->p );
  return true;
}

/* correct the estimate with a measurement from the cross covariance Pxy of the state and the measurement
 * and the covariance of the predicted measurement, which are already stored in _ph and s for the full
 * measurement, respectively. */
bool _dzKFDataCorrectCov(dzKFData *data, const zVec y, const zVec yhat)
{
  zVecSubNC( y, yhat, data->e ); /* innovation */
  zMatAddNCDRC( data->s, data->r ); /* S = Pyy + R */
  if( _dzKFDataSelect( data ) == 0 ){ /* no measurement */
    data->nis = 0;
    return true;
  }
  if( !_dzKFDataGain( data ) ) return false;
  _dzKFDataCorrectState( data );
  /* P <- P - K S K^T = P - K Pxy^T */
  zMulMatMatTNC( data->k, data->_ph, data->_t );
  zMatSubNCDRC( data->p, data->_t );
  _dzKFSymmetrize( data->p );
  return true;
}

/* stack the state estimate and the covariance in a vector as [x; P], where P is stored row by row. */
void _dzKFDataStack(const dzKFData *data, zVec xp)
{
  int n;

  n = zVecSizeNC(data->x);
  zRawVecCopy( zVecBufNC(data->x), zVecBufNC(xp), n );
  zRawVecCopy( zMatBufNC(data->p), zVecBufNC(xp)+n, n*n );
}

/* unstack the state estimate and the covariance from a vector, and symmetrize the covariance. */
void _dzKFDataUnstack(dzKFData *data, const zVec xp)
{
  int n;

  n = zVecSizeNC(data->x);
  zRawVecCopy( zVecBufNC(xp), zVecBufNC(data->x), n );
  zRawVecCopy( zVecBufNC(xp)+n, zMatBufNC(data->p), n*n );
  _dzKFSymmetrize( data->p );
}

/* time derivative of the covariance dP = F P + P F^T + Q, where P and dP are stored row by row. */
void _dzKFDataCovDiff(const dzKFData *data, const zMat f, const double *p, double *dp)
{
  double v;
  int n, i, j, k;

  n = zVecSizeNC(data->x);
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ ){
      v = zMatElemNC(data->q,i,j);
      for( k=0; k<n; k++ )
        v += zMatElemNC(f,i,k) * p[k*n+j] + p[i*n+k] * zMatElemNC(f,j,k);
      dp[i*n+j] = v;
    }
}
