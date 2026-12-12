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
  data->_e = data->_b = data->_kr = NULL;
  data->_ph = data->_s = data->_l = data->_m = data->_t = data->_krm = NULL;
  data->_index = NULL;
  return data;
}

/* allocate the common data of Kalman filters. */
bool dzKFDataAlloc(dzKFData *data, int dim, int meassize)
{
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
  data->_e = zVecAlloc( meassize );
  data->_ph = zMatAlloc( dim, meassize );
  data->_s = zMatAllocSqr( meassize );
  data->_l = zMatAllocSqr( meassize );
  data->_index = zIndexCreate( meassize );
  data->_b = zVecAlloc( meassize );
  data->_kr = zVecAlloc( meassize );
  data->_m = zMatAllocSqr( dim );
  data->_t = zMatAllocSqr( dim );
  data->_krm = zMatAlloc( dim, meassize );
  if( !data->x || !data->p || !data->q || !data->r || !data->p0 || !data->k ||
      !data->_e || !data->_ph || !data->_s || !data->_l || !data->_index || !data->_b || !data->_kr ||
      !data->_m || !data->_t || !data->_krm ){
    dzKFDataDestroy( data );
    return false;
  }
  zMatIdentNC( data->p0 );
  zMatIdentNC( data->r );
  dzKFDataReset( data );
  return true;
}

/* destroy the common data of Kalman filters. */
void dzKFDataDestroy(dzKFData *data)
{
  zVecFreeAtOnce( 4, data->x, data->_e, data->_b, data->_kr );
  zMatFreeAtOnce( 11, data->p, data->q, data->r, data->p0, data->k,
    data->_ph, data->_s, data->_l, data->_m, data->_t, data->_krm );
  zIndexFree( data->_index );
  dzKFDataInit( data );
}

/* reset the estimate of the common data of Kalman filters. */
void dzKFDataReset(dzKFData *data)
{
  zVecZero( data->x );
  zMatCopyNC( data->p0, data->p );
}

/* compute the Kalman gain K = Pxy S^-1, where Pxy and S are already stored in _ph and _s, respectively. */
static bool _dzKFDataGainCov(dzKFData *data)
{
  int i;

  _dzKFSymmetrize( data->_s );
  zMatColResize( data->_l, zMatRowSizeNC(data->_s) ); /* restore the size adjusted to the rank */
  if( zMatDecompCholesky( data->_s, data->_l, data->_index ) < zMatRowSizeNC(data->_s) ){
    ZRUNERROR( DZ_ERR_KF_INNOVCOV_NOT_PD );
    return false;
  }
  /* since S is symmetric, the i-th row of K is S^-1 times the i-th row of Pxy. */
  for( i=0; i<zMatRowSizeNC(data->k); i++ ){
    zMatGetRowNC( data->_ph, i, data->_b );
    if( !zLESolveCholesky( data->_l, data->_b, data->_kr, data->_index ) ) return false;
    zMatPutRowNC( data->k, i, data->_kr );
  }
  return true;
}

/* compute the Kalman gain K = P H^T S^-1, where S = H P H^T + R. */
static bool _dzKFDataGain(dzKFData *data, const zMat h)
{
  zMulMatMatTNC( data->p, h, data->_ph );
  zMulMatMatNC( h, data->_ph, data->_s );
  zMatAddNCDRC( data->_s, data->r );
  return _dzKFDataGainCov( data );
}

/* correct the estimate with a measurement. */
bool dzKFDataCorrect(dzKFData *data, const zVec y, const zVec yhat, const zMat h)
{
  int i;

  if( !_dzKFDataGain( data, h ) ) return false;
  zVecSubNC( y, yhat, data->_e ); /* innovation */
  for( i=0; i<zVecSizeNC(data->x); i++ )
    zVecElemNC(data->x,i) += zRawVecInnerProd( zMatRowBufNC(data->k,i), zVecBufNC(data->_e), zVecSizeNC(data->_e) );
  /* Joseph's form P <- ( I - K H ) P ( I - K H )^T + K R K^T */
  zMulMatMatNC( data->k, h, data->_m );
  zMatRevNCDRC( data->_m );
  for( i=0; i<zMatRowSizeNC(data->_m); i++ )
    zMatElemNC(data->_m,i,i) += 1.0;
  zMulMatMatNC( data->_m, data->p, data->_t );
  zMulMatMatTNC( data->_t, data->_m, data->p );
  zMulMatMatNC( data->k, data->r, data->_krm );
  zMulMatMatTNC( data->_krm, data->k, data->_t );
  zMatAddNCDRC( data->p, data->_t );
  _dzKFSymmetrize( data->p );
  return true;
}

/* correct the estimate with a measurement from the cross covariance Pxy of the state and the measurement
 * and the covariance of the predicted measurement, which are already stored in _ph and _s, respectively. */
bool _dzKFDataCorrectCov(dzKFData *data, const zVec y, const zVec yhat)
{
  int i;

  zMatAddNCDRC( data->_s, data->r ); /* S = Pyy + R */
  if( !_dzKFDataGainCov( data ) ) return false;
  zVecSubNC( y, yhat, data->_e ); /* innovation */
  for( i=0; i<zVecSizeNC(data->x); i++ )
    zVecElemNC(data->x,i) += zRawVecInnerProd( zMatRowBufNC(data->k,i), zVecBufNC(data->_e), zVecSizeNC(data->_e) );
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
void _dzKFDataCovDif(const dzKFData *data, const zMat f, const double *p, double *dp)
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
