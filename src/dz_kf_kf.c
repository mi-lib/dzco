/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_kf - Kalman filter of a linear system
 */

#include <dzco/dz_kf.h>

/* time derivatives of the state estimate and the covariance stacked in a vector as [x; P]. */
static zVec _dzKFStateCovDiff(double t, zVec xp, void *util, zVec dxp)
{
  dzKF *kf;
  zMat a;
  double *x;
  int n, i;

  kf = (dzKF *)util;
  a = dzKFLin(kf)->a;
  n = dzKFDim(kf);
  x = zVecBufNC(xp);
  for( i=0; i<n; i++ ) /* dx = A x + B u */
    zVecSetElemNC( dxp, i, zRawVecInnerProd( zMatRowBufNC(a,i), x, n ) + zVecElemNC(kf->_bu,i) );
  _dzKFDataCovDiff( &kf->data, a, x+n, zVecBufNC(dxp)+n ); /* dP = A P + P A^T + Q */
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
         zODECreate( &kf->_ode, n + n*n, 0, _dzKFStateCovDiff ) ? true : false;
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
bool dzKFPredict(dzKF *kf, const zVec input, double dt)
{
  zMulMatVecNC( dzKFLin(kf)->b, input, kf->_bu );
  _dzKFDataStack( &kf->data, kf->_xp );
  zODEUpdate( &kf->_ode, 0, kf->_xp, dt, kf );
  _dzKFDataUnstack( &kf->data, kf->_xp );
  return true;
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
  return dzKFPredict( kf, input, dt ) && dzKFCorrect( kf, input, meas );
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
