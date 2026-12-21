/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_ukf - unscented Kalman filter
 */

#include <dzco/dz_kf.h>

/* default parameters of the unscented transform */
#define DZ_UKF_ALPHA_DEFAULT 1.0
#define DZ_UKF_BETA_DEFAULT  2.0
#define DZ_UKF_KAPPA_DEFAULT 0.0

/* compute the scale of the sigma points and the weights from the parameters. */
static void _dzUKFSetWeight(dzUKF *ukf)
{
  double c;

  c = zSqr( ukf->alpha ) * ( dzUKFDim(ukf) + ukf->kappa ); /* n + lambda */
  ukf->_gamma = sqrt( c );
  ukf->_wm0 = 1 - dzUKFDim(ukf) / c;
  ukf->_wc0 = ukf->_wm0 + 1 - zSqr( ukf->alpha ) + ukf->beta;
  ukf->_wi = 0.5 / c;
}

/* set the parameters of the unscented transform. */
bool dzUKFSetParam(dzUKF *ukf, double alpha, double beta, double kappa)
{
  if( alpha <= 0 || dzUKFDim(ukf) + kappa <= 0 ){
    ZRUNERROR( DZ_ERR_UKF_INVALID_PARAM, alpha, kappa, dzUKFDim(ukf) );
    return false;
  }
  ukf->alpha = alpha;
  ukf->beta = beta;
  ukf->kappa = kappa;
  _dzUKFSetWeight( ukf );
  return true;
}

/* factorize a covariance P into L D L^T by the symmetric decomposition with diagonal pivoting, where
 * the columns of L are put into the first r columns of _l, the signs of the pivots, the diagonal
 * components of D, are put into _sign, and r is the rank of P. The working matrix _p is destroyed, and
 * P can be _p. The decomposition stops when the largest absolute diagonal component of the remainder is
 * not greater than zTOL times the largest absolute diagonal component of P. A covariance in the
 * intermediate stages of the integration can be slightly indefinite if it is degenerated, for which a
 * negative pivot is accepted. If strict is true and a negative pivot is found, P is regarded as not
 * positive semidefinite, and -1 is returned. Otherwise, the rank r is returned. */
static int _dzUKFFactor(dzUKF *ukf, const zMat p, bool strict)
{
  zMat w;
  double dmax = 0, tol, d;
  int n, r, i, j, k, jmax;

  w = ukf->_p;
  if( p != w ) zMatCopyNC( p, w );
  n = zMatRowSizeNC(w);
  for( i=0; i<n; i++ ){
    if( ( d = fabs( zMatElemNC(w,i,i) ) ) > dmax ) dmax = d;
    zIndexSetElemNC( ukf->_index, i, 0 ); /* not yet chosen as a pivot */
  }
  tol = zTOL * dmax;
  for( r=0; r<n; r++ ){
    for( jmax=-1, j=0; j<n; j++ ) /* the largest absolute diagonal component of the remainder */
      if( !zIndexElemNC(ukf->_index,j) && ( jmax < 0 || fabs( zMatElemNC(w,j,j) ) > fabs( zMatElemNC(w,jmax,jmax) ) ) ) jmax = j;
    if( fabs( zMatElemNC(w,jmax,jmax) ) <= tol ) break;
    if( zMatElemNC(w,jmax,jmax) < 0 ){
      if( strict ) return -1;
      zIndexSetElemNC( ukf->_sign, r, -1 );
    } else
      zIndexSetElemNC( ukf->_sign, r, 1 );
    zIndexSetElemNC( ukf->_index, jmax, 1 );
    d = 1.0 / sqrt( fabs( zMatElemNC(w,jmax,jmax) ) );
    for( i=0; i<n; i++ )
      zMatSetElemNC( ukf->_l, i, r, zIndexElemNC(ukf->_index,i) && i != jmax ? 0 : zMatElemNC(w,i,jmax) * d );
    for( i=0; i<n; i++ ) /* remainder W - d_r l_r l_r^T */
      if( !zIndexElemNC(ukf->_index,i) )
        for( k=0; k<n; k++ )
          if( !zIndexElemNC(ukf->_index,k) )
            zMatElemNC(w,i,k) -= zIndexElemNC(ukf->_sign,r) * zMatElemNC(ukf->_l,i,r) * zMatElemNC(ukf->_l,k,r);
  }
  return r;
}

/* the sigma point x + sign gamma l_j, where l_j is the j-th column of the factor of the covariance. */
static zVec _dzUKFSigmaPoint(dzUKF *ukf, const double *x, int j, double sign)
{
  int i;

  for( i=0; i<zVecSizeNC(ukf->_xs); i++ )
    zVecSetElemNC( ukf->_xs, i, x[i] + sign * ukf->_gamma * zMatElemNC(ukf->_l,i,j) );
  return ukf->_xs;
}

/* time derivatives of the state estimate and the covariance stacked in a vector as [x; P], where the
 * input held during the prediction is passed through the hidden member _input of the model. The sigma
 * points are chosen only along the r columns of the factor, and the weights of those along a column
 * with a negative pivot are negated, so that the weighted sample mean and covariance of the sigma
 * points coincide with x and P even if P is slightly indefinite. The weight of the center point is
 * adjusted so that the sum of the weights is one. */
static zVec _dzUKFStateCovDiff(double t, zVec xp, void *util, zVec dxp)
{
  dzUKF *ukf;
  double *x, *dx, *dp, *fp, *fm, w, g, df_i;
  int n, r, i, j, k, sum_sign = 0;

  ukf = (dzUKF *)util;
  n = dzUKFDim(ukf);
  x = zVecBufNC(xp);
  dx = zVecBufNC(dxp);
  dp = dx + n;
  zRawVecCopy( x+n, zMatBufNC(ukf->_p), n*n );
  r = _dzUKFFactor( ukf, ukf->_p, false );
  for( k=0; k<r; k++ ) sum_sign += zIndexElemNC(ukf->_sign,k);
  /* center point */
  zRawVecCopy( x, zVecBufNC(ukf->_xs), n );
  dzNLinStateDiff( dzUKFNLin(ukf), t, ukf->_xs, ukf->nlin._input, ukf->_f0 );
  w = ukf->_wm0 + 2 * ( n - sum_sign ) * ukf->_wi;
  for( i=0; i<n; i++ ){
    dx[i] = w * zVecElemNC(ukf->_f0,i);
    for( j=0; j<n; j++ )
      dp[i*n+j] = zMatElemNC(ukf->data.q,i,j);
  }
  /* pairs of sigma points */
  fp = zVecBufNC(ukf->_fp);
  fm = zVecBufNC(ukf->_fm);
  for( k=0; k<r; k++ ){
    dzNLinStateDiff( dzUKFNLin(ukf), t, _dzUKFSigmaPoint( ukf, x, k, 1 ), ukf->nlin._input, ukf->_fp );
    dzNLinStateDiff( dzUKFNLin(ukf), t, _dzUKFSigmaPoint( ukf, x, k,-1 ), ukf->nlin._input, ukf->_fm );
    w = zIndexElemNC(ukf->_sign,k) * ukf->_wi;
    g = w * ukf->_gamma;
    for( i=0; i<n; i++ ){
      dx[i] += w * ( fp[i] + fm[i] );
      df_i = fp[i] - fm[i];
      for( j=0; j<n; j++ ) /* g ( l_k ( f+ - f- )^T + ( f+ - f- ) l_k^T ) */
        dp[i*n+j] += g * ( zMatElemNC(ukf->_l,i,k) * ( fp[j] - fm[j] ) + df_i * zMatElemNC(ukf->_l,j,k) );
    }
  }
  return dxp;
}

/* initialize an unscented Kalman filter. */
dzUKF *dzUKFInit(dzUKF *ukf)
{
  dzNLinInit( dzUKFNLin(ukf) );
  dzKFDataInit( &ukf->data );
  ukf->alpha = DZ_UKF_ALPHA_DEFAULT;
  ukf->beta = DZ_UKF_BETA_DEFAULT;
  ukf->kappa = DZ_UKF_KAPPA_DEFAULT;
  ukf->_gamma = ukf->_wm0 = ukf->_wc0 = ukf->_wi = 0;
  ukf->_xp = ukf->_xs = ukf->_f0 = ukf->_fp = ukf->_fm = ukf->_yhat = ukf->_y = NULL;
  ukf->_p = ukf->_l = ukf->_ys = NULL;
  ukf->_index = ukf->_sign = NULL;
  zODEInit( &ukf->_ode );
  return ukf;
}

/* allocate an unscented Kalman filter. */
bool dzUKFAlloc(dzUKF *ukf, const dzNLinCom *com, void *util, int dim, int insize, int meassize)
{
  dzUKFInit( ukf );
  if( !dzNLinAlloc( dzUKFNLin(ukf), com, util, dim, insize, meassize ) ) return false;
  zODEAssign( &ukf->_ode, RKG, NULL, NULL ); /* Runge-Kutta-Gill's method */
  if( !dzKFDataAlloc( &ukf->data, dim, meassize ) ||
      !( ukf->_xp = zVecAlloc( dim + dim*dim ) ) ||
      !( ukf->_p = zMatAllocSqr( dim ) ) ||
      !( ukf->_l = zMatAllocSqr( dim ) ) ||
      !( ukf->_index = zIndexCreate( dim ) ) ||
      !( ukf->_sign = zIndexCreate( dim ) ) ||
      !( ukf->_xs = zVecAlloc( dim ) ) ||
      !( ukf->_f0 = zVecAlloc( dim ) ) ||
      !( ukf->_fp = zVecAlloc( dim ) ) ||
      !( ukf->_fm = zVecAlloc( dim ) ) ||
      !( ukf->_ys = zMatAlloc( 2*dim+1, meassize ) ) ||
      !( ukf->_yhat = zVecAlloc( meassize ) ) ||
      !( ukf->_y = zVecAlloc( meassize ) ) ||
      !zODECreate( &ukf->_ode, dim + dim*dim, 0, _dzUKFStateCovDiff ) ){
    dzUKFDestroy( ukf );
    return false;
  }
  _dzUKFSetWeight( ukf );
  return true;
}

/* destroy an unscented Kalman filter. */
void dzUKFDestroy(dzUKF *ukf)
{
  dzNLinDestroy( dzUKFNLin(ukf) );
  dzKFDataDestroy( &ukf->data );
  zVecFreeAtOnce( 7, ukf->_xp, ukf->_xs, ukf->_f0, ukf->_fp, ukf->_fm, ukf->_yhat, ukf->_y );
  zMatFreeAtOnce( 3, ukf->_p, ukf->_l, ukf->_ys );
  zIndexFree( ukf->_index );
  zIndexFree( ukf->_sign );
  zODEDestroy( &ukf->_ode );
  dzUKFInit( ukf );
}

/* reset the estimate of an unscented Kalman filter. */
void dzUKFReset(dzUKF *ukf)
{
  dzKFDataReset( &ukf->data );
}

/* predict the estimate of an unscented Kalman filter after a time step. */
bool dzUKFPredict(dzUKF *ukf, double t, const zVec input, double dt)
{
  if( _dzUKFFactor( ukf, dzUKFCov(ukf), true ) < 0 ){
    ZRUNERROR( DZ_ERR_UKF_COV_NOT_PSD );
    return false;
  }
  ukf->nlin._input = input;
  _dzKFDataStack( &ukf->data, ukf->_xp );
  zODEUpdate( &ukf->_ode, t, ukf->_xp, dt, ukf );
  _dzKFDataUnstack( &ukf->data, ukf->_xp );
  ukf->nlin._input = NULL;
  return true;
}

/* correct the estimate of an unscented Kalman filter with a measurement. */
bool dzUKFCorrect(dzUKF *ukf, double t, const zVec input, const zVec meas)
{
  double *x, *yi, w0, g;
  int n, m, r, i, j, k;

  n = dzUKFDim(ukf);
  m = dzUKFMeasSize(ukf);
  if( ( r = _dzUKFFactor( ukf, dzUKFCov(ukf), true ) ) < 0 ){
    ZRUNERROR( DZ_ERR_UKF_COV_NOT_PSD );
    return false;
  }
  x = zVecBufNC(dzUKFState(ukf));
  _dzKFDataResetSize( &ukf->data );
  /* predicted measurements at the center point and the pairs of sigma points */
  zVecCopyNC( dzUKFState(ukf), ukf->_xs );
  dzNLinOutput( dzUKFNLin(ukf), t, ukf->_xs, input, ukf->_yhat );
  zMatPutRowNC( ukf->_ys, 0, ukf->_yhat );
  for( k=0; k<r; k++ ){
    dzNLinOutput( dzUKFNLin(ukf), t, _dzUKFSigmaPoint( ukf, x, k, 1 ), input, ukf->_yhat );
    zMatPutRowNC( ukf->_ys, 1+k, ukf->_yhat );
    dzNLinOutput( dzUKFNLin(ukf), t, _dzUKFSigmaPoint( ukf, x, k,-1 ), input, ukf->_yhat );
    zMatPutRowNC( ukf->_ys, 1+r+k, ukf->_yhat );
  }
  /* mean of the predicted measurement */
  w0 = 2 * ( n - r ) * ukf->_wi; /* weight of the points merged into the center point */
  for( j=0; j<m; j++ ){
    zVecSetElemNC( ukf->_yhat, j, ( ukf->_wm0 + w0 ) * zMatElemNC(ukf->_ys,0,j) );
    for( k=1; k<=2*r; k++ )
      zVecElemNC(ukf->_yhat,j) += ukf->_wi * zMatElemNC(ukf->_ys,k,j);
  }
  /* deviations of the predicted measurements from the mean */
  for( k=0; k<=2*r; k++ ){
    yi = zMatRowBufNC(ukf->_ys,k);
    for( j=0; j<m; j++ ) yi[j] -= zVecElemNC(ukf->_yhat,j);
  }
  /* covariance of the predicted measurement */
  zMatZero( ukf->data.s );
  for( k=0; k<=2*r; k++ ){
    yi = zMatRowBufNC(ukf->_ys,k);
    w0 = k == 0 ? ukf->_wc0 + 2 * ( n - r ) * ukf->_wi : ukf->_wi;
    for( i=0; i<m; i++ )
      for( j=0; j<m; j++ )
        zMatElemNC(ukf->data.s,i,j) += w0 * yi[i] * yi[j];
  }
  /* cross covariance of the state and the measurement g sum_k l_k ( Y+_k - Y-_k )^T */
  g = ukf->_gamma * ukf->_wi;
  zMatZero( ukf->data._ph );
  for( k=0; k<r; k++ )
    for( i=0; i<n; i++ )
      for( j=0; j<m; j++ )
        zMatElemNC(ukf->data._ph,i,j) += g * zMatElemNC(ukf->_l,i,k) *
          ( zMatElemNC(ukf->_ys,1+k,j) - zMatElemNC(ukf->_ys,1+r+k,j) );
  return _dzKFDataCorrectCov( &ukf->data, meas, ukf->_yhat );
}

/* update the estimate of an unscented Kalman filter with an input and a measurement. */
bool dzUKFUpdate(dzUKF *ukf, double t, const zVec input, const zVec meas, double dt)
{
  return dzUKFPredict( ukf, t, input, dt ) && dzUKFCorrect( ukf, t + dt, input, meas );
}
