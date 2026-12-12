/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf - Kalman filter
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
  data->x = data->x0 = NULL;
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
  data->x0 = zVecAlloc( dim );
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
  if( !data->x || !data->p || !data->q || !data->r || !data->x0 || !data->p0 || !data->k ||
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
  zVecFreeAtOnce( 5, data->x, data->x0, data->_e, data->_b, data->_kr );
  zMatFreeAtOnce( 11, data->p, data->q, data->r, data->p0, data->k,
    data->_ph, data->_s, data->_l, data->_m, data->_t, data->_krm );
  zIndexFree( data->_index );
  dzKFDataInit( data );
}

/* reset the estimate of the common data of Kalman filters. */
void dzKFDataReset(dzKFData *data)
{
  zVecCopyNC( data->x0, data->x );
  zMatCopyNC( data->p0, data->p );
}

/* compute the Kalman gain K = P H^T S^-1, where S = H P H^T + R. */
static bool _dzKFDataGain(dzKFData *data, const zMat h)
{
  int i;

  zMulMatMatTNC( data->p, h, data->_ph );
  zMulMatMatNC( h, data->_ph, data->_s );
  zMatAddNCDRC( data->_s, data->r );
  _dzKFSymmetrize( data->_s );
  zMatColResize( data->_l, zMatRowSizeNC(data->_s) ); /* restore the size adjusted to the rank */
  if( zMatDecompCholesky( data->_s, data->_l, data->_index ) < zMatRowSizeNC(data->_s) ){
    ZRUNERROR( DZ_ERR_KF_INNOVCOV_NOT_PD );
    return false;
  }
  /* since S is symmetric, the i-th row of K is S^-1 times the i-th row of P H^T. */
  for( i=0; i<zMatRowSizeNC(data->k); i++ ){
    zMatGetRowNC( data->_ph, i, data->_b );
    if( !zLESolveCholesky( data->_l, data->_b, data->_kr, data->_index ) ) return false;
    zMatPutRowNC( data->k, i, data->_kr );
  }
  return true;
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

/* Kalman filter */

/* time derivatives of the state estimate and the covariance stacked in a vector as [x; P] where P is
 * stored row by row. */
static zVec _dzKFStateCovDif(double t, zVec xp, void *util, zVec dxp)
{
  dzKF *kf;
  zMat a, q;
  double *x, *p, *dx, *dp, v;
  int n, i, j, k;

  kf = (dzKF *)util;
  a = dzKFLin(kf)->a;
  q = kf->data.q;
  n = dzKFDim(kf);
  x = zVecBufNC(xp);
  p = x + n;
  dx = zVecBufNC(dxp);
  dp = dx + n;
  for( i=0; i<n; i++ ) /* dx = A x + B u */
    dx[i] = zRawVecInnerProd( zMatRowBufNC(a,i), x, n ) + zVecElemNC(kf->_bu,i);
  for( i=0; i<n; i++ ) /* dP = A P + P A^T + Q */
    for( j=0; j<n; j++ ){
      v = zMatElemNC(q,i,j);
      for( k=0; k<n; k++ )
        v += zMatElemNC(a,i,k) * p[k*n+j] + p[i*n+k] * zMatElemNC(a,j,k);
      dp[i*n+j] = v;
    }
  return dxp;
}

/* initialize a Kalman filter. */
dzKF *dzKFInit(dzKF *kf)
{
  dzLinInit( dzKFLin(kf) );
  dzKFDataInit( &kf->data );
  kf->_xp = kf->_bu = kf->_yhat = kf->_y = NULL;
  zODEInit( &kf->_ode );
  return kf;
}

/* allocate the working memory of a Kalman filter of which the model is already given. */
static bool _dzKFAllocWork(dzKF *kf)
{
  int n;

  if( ( n = dzKFDim(kf) ) <= 0 ){
    ZRUNERROR( DZ_ERR_KF_INVALID_SIZE, n, dzKFMeasSize(kf) );
    return false;
  }
  if( !dzKFDataAlloc( &kf->data, n, dzKFMeasSize(kf) ) ) return false;
  kf->_xp = zVecAlloc( n + n*n );
  kf->_bu = zVecAlloc( n );
  kf->_yhat = zVecAlloc( dzKFMeasSize(kf) );
  kf->_y = zVecAlloc( dzKFMeasSize(kf) );
  zODEAssign( &kf->_ode, RKG, NULL, NULL ); /* Runge-Kutta-Gill's method */
  return kf->_xp && kf->_bu && kf->_yhat && kf->_y &&
         zODECreate( &kf->_ode, n + n*n, 0, _dzKFStateCovDif ) ? true : false;
}

/* allocate a Kalman filter. */
bool dzKFAlloc(dzKF *kf, int dim, int insize, int meassize)
{
  dzKFInit( kf );
  if( dim <= 0 ){
    ZRUNERROR( DZ_ERR_KF_INVALID_SIZE, dim, meassize );
    return false;
  }
  if( !dzLinAlloc( dzKFLin(kf), dim, insize, meassize ) || !_dzKFAllocWork( kf ) ){
    dzKFDestroy( kf );
    return false;
  }
  return true;
}

/* destroy a Kalman filter. */
void dzKFDestroy(dzKF *kf)
{
  dzLinDestroy( dzKFLin(kf) );
  dzKFDataDestroy( &kf->data );
  zVecFreeAtOnce( 4, kf->_xp, kf->_bu, kf->_yhat, kf->_y );
  zODEDestroy( &kf->_ode );
  dzKFInit( kf );
}

/* reset the estimate of a Kalman filter. */
void dzKFReset(dzKF *kf)
{
  dzKFDataReset( &kf->data );
}

/* predict the estimate of a Kalman filter after a time step. */
void dzKFPredict(dzKF *kf, const zVec input, double dt)
{
  int n;

  n = dzKFDim(kf);
  zMulMatVecNC( dzKFLin(kf)->b, input, kf->_bu );
  zRawVecCopy( zVecBufNC(kf->data.x), zVecBufNC(kf->_xp), n );
  zRawVecCopy( zMatBufNC(kf->data.p), zVecBufNC(kf->_xp)+n, n*n );
  zODEUpdate( &kf->_ode, 0, kf->_xp, dt, kf );
  zRawVecCopy( zVecBufNC(kf->_xp), zVecBufNC(kf->data.x), n );
  zRawVecCopy( zVecBufNC(kf->_xp)+n, zMatBufNC(kf->data.p), n*n );
  _dzKFSymmetrize( kf->data.p );
}

/* correct the estimate of a Kalman filter with a measurement. */
bool dzKFCorrect(dzKF *kf, const zVec input, const zVec meas)
{
  int i;

  for( i=0; i<dzKFMeasSize(kf); i++ ) /* predicted measurement C x + D u */
    zVecSetElemNC( kf->_yhat, i,
      zRawVecInnerProd( zMatRowBufNC(dzKFLin(kf)->c,i), zVecBufNC(kf->data.x), dzKFDim(kf) ) +
      zRawVecInnerProd( zMatRowBufNC(dzKFLin(kf)->d,i), zVecBufNC(input), dzKFInputSize(kf) ) );
  return dzKFDataCorrect( &kf->data, meas, kf->_yhat, dzKFLin(kf)->c );
}

/* update the estimate of a Kalman filter with an input and a measurement. */
bool dzKFUpdate(dzKF *kf, const zVec input, const zVec meas, double dt)
{
  dzKFPredict( kf, input, dt );
  return dzKFCorrect( kf, input, meas );
}

/* ZTK */

/* read a square matrix of the given size. */
static void *_dzKFMatFromZTK(zMat m, ZTK *ztk)
{
  zMat src;
  void *ret = NULL;

  if( !( src = zMatFromZTK( ztk ) ) ) return NULL;
  if( zMatSizeEqual( src, m ) ){
    zMatCopyNC( src, m );
    ret = m;
  } else
    ZRUNERROR( DZ_ERR_KF_SIZMIS, zMatRowSizeNC(src), zMatColSizeNC(src), zMatRowSizeNC(m), zMatColSizeNC(m) );
  zMatFree( src );
  return ret;
}

static void *_dzKFQFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _dzKFMatFromZTK( dzKFProcNoiseCov((dzKF*)obj), ztk ) ? obj : NULL;
}
static void *_dzKFRFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _dzKFMatFromZTK( dzKFMeasNoiseCov((dzKF*)obj), ztk ) ? obj : NULL;
}

static bool _dzKFQFPrintZTK(FILE *fp, int i, const void *prp){
  zMatFPrint( fp, dzKFProcNoiseCov((dzKF*)prp) );
  return true;
}
static bool _dzKFRFPrintZTK(FILE *fp, int i, const void *prp){
  zMatFPrint( fp, dzKFMeasNoiseCov((dzKF*)prp) );
  return true;
}

static const ZTKPrp __ztk_prp_dzkf[] = {
  { ZTK_KEY_DZCO_KF_Q, 1, _dzKFQFromZTK, _dzKFQFPrintZTK },
  { ZTK_KEY_DZCO_KF_R, 1, _dzKFRFromZTK, _dzKFRFPrintZTK },
};

dzKF *dzKFFromZTK(dzKF *kf, ZTK *ztk)
{
  dzKFInit( kf );
  if( !dzLinFromZTK( dzKFLin(kf), ztk ) ) return NULL;
  if( !_dzKFAllocWork( kf ) || !_ZTKEvalKey( kf, NULL, ztk, __ztk_prp_dzkf ) ){
    dzKFDestroy( kf );
    return NULL;
  }
  return kf;
}

void dzKFFPrintZTK(FILE *fp, const dzKF *kf)
{
  dzLinFPrintZTK( fp, dzKFLin(kf) );
  _ZTKPrpKeyFPrint( fp, kf, __ztk_prp_dzkf );
}
