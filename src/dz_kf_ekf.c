/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_ekf - extended Kalman filter
 */

#include <dzco/dz_kf.h>

/* time derivatives of the state estimate and the covariance stacked in a vector as [x; P], where the
 * input held during the prediction is passed through the hidden member _input of the model. */
static zVec _dzEKFStateCovDiff(double t, zVec xp, void *util, zVec dxp)
{
  dzEKF *ekf;
  int n;

  ekf = (dzEKF *)util;
  n = dzEKFDim(ekf);
  zRawVecCopy( zVecBufNC(xp), zVecBufNC(ekf->_xs), n );
  dzNLinStateDiff( dzEKFNLin(ekf), t, ekf->_xs, ekf->nlin._input, ekf->_dx ); /* dx = f(t,x,u) */
  zRawVecCopy( zVecBufNC(ekf->_dx), zVecBufNC(dxp), n );
  dzNLinStateJacobi( dzEKFNLin(ekf), t, ekf->_xs, ekf->nlin._input, ekf->_f );
  _dzKFDataCovDiff( &ekf->data, ekf->_f, zVecBufNC(xp)+n, zVecBufNC(dxp)+n ); /* dP = F P + P F^T + Q */
  return dxp;
}

/* initialize an extended Kalman filter. */
dzEKF *dzEKFInit(dzEKF *ekf)
{
  dzNLinInit( dzEKFNLin(ekf) );
  dzKFDataInit( &ekf->data );
  ekf->_xp = ekf->_xs = ekf->_dx = ekf->_yhat = ekf->_y = NULL;
  ekf->_f = ekf->_h = NULL;
  zODEInit( &ekf->_ode );
  return ekf;
}

/* allocate an extended Kalman filter. */
bool dzEKFAlloc(dzEKF *ekf, const dzNLinCom *com, void *util, int dim, int insize, int meassize)
{
  dzEKFInit( ekf );
  if( !dzNLinAlloc( dzEKFNLin(ekf), com, util, dim, insize, meassize ) ) return false;
  zODEAssign( &ekf->_ode, RKG, NULL, NULL ); /* Runge-Kutta-Gill's method */
  if( !dzKFDataAlloc( &ekf->data, dim, meassize ) ||
      !( ekf->_xp = zVecAlloc( dim + dim*dim ) ) ||
      !( ekf->_xs = zVecAlloc( dim ) ) ||
      !( ekf->_dx = zVecAlloc( dim ) ) ||
      !( ekf->_f = zMatAllocSqr( dim ) ) ||
      !( ekf->_h = zMatAlloc( meassize, dim ) ) ||
      !( ekf->_yhat = zVecAlloc( meassize ) ) ||
      !( ekf->_y = zVecAlloc( meassize ) ) ||
      !zODECreate( &ekf->_ode, dim + dim*dim, 0, _dzEKFStateCovDiff ) ){
    dzEKFDestroy( ekf );
    return false;
  }
  return true;
}

/* destroy an extended Kalman filter. */
void dzEKFDestroy(dzEKF *ekf)
{
  dzNLinDestroy( dzEKFNLin(ekf) );
  dzKFDataDestroy( &ekf->data );
  zVecFreeAtOnce( 5, ekf->_xp, ekf->_xs, ekf->_dx, ekf->_yhat, ekf->_y );
  zMatFreeAtOnce( 2, ekf->_f, ekf->_h );
  zODEDestroy( &ekf->_ode );
  dzEKFInit( ekf );
}

/* reset the estimate of an extended Kalman filter. */
void dzEKFReset(dzEKF *ekf)
{
  dzKFDataReset( &ekf->data );
}

/* predict the estimate of an extended Kalman filter after a time step. */
bool dzEKFPredict(dzEKF *ekf, double t, const zVec input, double dt)
{
  ekf->nlin._input = input;
  _dzKFDataStack( &ekf->data, ekf->_xp );
  zODEUpdate( &ekf->_ode, t, ekf->_xp, dt, ekf );
  _dzKFDataUnstack( &ekf->data, ekf->_xp );
  ekf->nlin._input = NULL;
  return true;
}

/* correct the estimate of an extended Kalman filter with a measurement. */
bool dzEKFCorrect(dzEKF *ekf, double t, const zVec input, const zVec meas)
{
  dzNLinOutput( dzEKFNLin(ekf), t, dzEKFState(ekf), input, ekf->_yhat );
  dzNLinOutputJacobi( dzEKFNLin(ekf), t, dzEKFState(ekf), input, ekf->_h );
  return dzKFDataCorrect( &ekf->data, meas, ekf->_yhat, ekf->_h );
}

/* update the estimate of an extended Kalman filter with an input and a measurement. */
bool dzEKFUpdate(dzEKF *ekf, double t, const zVec input, const zVec meas, double dt)
{
  return dzEKFPredict( ekf, t, input, dt ) && dzEKFCorrect( ekf, t + dt, input, meas );
}
