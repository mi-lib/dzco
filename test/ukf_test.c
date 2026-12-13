#include <dzco/dz_sys.h>

#define DT 0.01

/* a linear system described as a nonlinear system, where util is an instance of dzLin. */
zVec lin_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  dzLin *lin;
  int i;

  lin = (dzLin *)util;
  for( i=0; i<zVecSizeNC(dx); i++ )
    zVecSetElemNC( dx, i,
      zRawVecInnerProd( zMatRowBufNC(lin->a,i), zVecBufNC(x), zVecSizeNC(x) ) +
      zRawVecInnerProd( zMatRowBufNC(lin->b,i), zVecBufNC(u), zVecSizeNC(u) ) );
  return dx;
}

zVec lin_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  dzLin *lin;
  int i;

  lin = (dzLin *)util;
  for( i=0; i<zVecSizeNC(y); i++ )
    zVecSetElemNC( y, i,
      zRawVecInnerProd( zMatRowBufNC(lin->c,i), zVecBufNC(x), zVecSizeNC(x) ) +
      zRawVecInnerProd( zMatRowBufNC(lin->d,i), zVecBufNC(u), zVecSizeNC(u) ) );
  return y;
}

const dzNLinCom lin_com = { lin_f, lin_h, NULL, NULL };

/* a symmetric positive semidefinite matrix L L^T + eps I, where L has the given number of columns. */
void rand_psd(zMat m, int rank, double eps)
{
  zMat l;
  int i;

  l = zMatAlloc( zMatRowSizeNC(m), rank );
  zMatRandUniform( l, -1, 1 );
  zMulMatMatTNC( l, l, m );
  for( i=0; i<zMatRowSizeNC(m); i++ ) zMatElemNC(m,i,i) += eps;
  zMatFree( l );
}

double vec_dist_rel(const zVec v1, const zVec v2)
{
  return zVecDist( v1, v2 ) / ( 1 + zVecNorm( v2 ) );
}

double mat_dist_rel(const zMat m1, const zMat m2)
{
  double d = 0, n = 0;
  int i, j;

  for( i=0; i<zMatRowSizeNC(m1); i++ )
    for( j=0; j<zMatColSizeNC(m1); j++ ){
      d += zSqr( zMatElemNC(m1,i,j) - zMatElemNC(m2,i,j) );
      n += zSqr( zMatElemNC(m2,i,j) );
    }
  return sqrt( d ) / ( 1 + sqrt( n ) );
}

/* an unscented Kalman filter of a linear system is compared with a Kalman filter, which does not
 * depend on the parameters of the unscented transform. The initial covariance and the process noise
 * can be degenerated. */
#define N_STEP 1000
bool check_linear(int rank_p0, int rank_q, double alpha, double beta, double kappa, double tol)
{
  dzKF kf;
  dzUKF ukf;
  zVec u, y;
  double err = 0, e;
  int i, j;
  bool result = true;

  dzKFAlloc( &kf, 3, 2, 2 );
  zMatRandUniform( dzKFLin(&kf)->a, -3, 3 );
  for( i=0; i<3; i++ ) zMatElemNC(dzKFLin(&kf)->a,i,i) -= 3;
  zMatRandUniform( dzKFLin(&kf)->b, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->c, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->d, -1, 1 );
  rand_psd( dzKFProcNoiseCov(&kf), rank_q, 0 );
  rand_psd( dzKFMeasNoiseCov(&kf), 2, 0.1 );
  rand_psd( dzKFInitCov(&kf), rank_p0, 0 );
  dzKFReset( &kf );
  zVecRandUniform( dzKFState(&kf), -1, 1 );
  dzUKFAlloc( &ukf, &lin_com, dzKFLin(&kf), 3, 2, 2 );
  if( !dzUKFSetParam( &ukf, alpha, beta, kappa ) ) result = false;
  zMatCopy( dzKFProcNoiseCov(&kf), dzUKFProcNoiseCov(&ukf) );
  zMatCopy( dzKFMeasNoiseCov(&kf), dzUKFMeasNoiseCov(&ukf) );
  zMatCopy( dzKFInitCov(&kf), dzUKFInitCov(&ukf) );
  dzUKFReset( &ukf );
  zVecCopy( dzKFState(&kf), dzUKFState(&ukf) );
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  for( i=0; i<N_STEP; i++ ){
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    for( j=0; j<2; j++ ){ /* a part of the measurement randomly selected */
      if( zRandI( 0, 1 ) ){
        dzKFMeasEnable( &kf, j );
        dzUKFMeasEnable( &ukf, j );
      } else{
        dzKFMeasDisable( &kf, j );
        dzUKFMeasDisable( &ukf, j );
      }
    }
    if( !dzKFUpdate( &kf, u, y, DT ) || !dzUKFUpdate( &ukf, i*DT, u, y, DT ) ) result = false;
    if( ( e = vec_dist_rel( dzUKFState(&ukf), dzKFState(&kf) ) ) > err ) err = e;
    if( ( e = mat_dist_rel( dzUKFCov(&ukf), dzKFCov(&kf) ) ) > err ) err = e;
    if( ( e = vec_dist_rel( dzUKFInnov(&ukf), dzKFInnov(&kf) ) ) > err ) err = e;
    if( ( e = mat_dist_rel( dzUKFInnovCov(&ukf), dzKFInnovCov(&kf) ) ) > err ) err = e;
    if( ( e = fabs( dzUKFNIS(&ukf) - dzKFNIS(&kf) ) / ( 1 + dzKFNIS(&kf) ) ) > err ) err = e;
  }
  if( err > tol ) eprintf( "difference from the Kalman filter = %g\n", err );
  dzKFDestroy( &kf );
  dzUKFDestroy( &ukf );
  zVecFree( u );
  zVecFree( y );
  return result && err <= tol;
}

void assert_linear(void)
{
  zAssert( dzUKFUpdate (linear system with measurement masks), check_linear( 3, 3, 1, 2, 0, 1.0e-10 ) );
  zAssert( dzUKFUpdate (linear system with other parameters), check_linear( 3, 3, 0.5, 0, 1, 1.0e-10 ) );
  zAssert( dzUKFUpdate (linear system with degenerated covariances), check_linear( 1, 1, 1, 2, 0, 1.0e-10 ) );
}

/* the unscented transform of y = x^2 gives the exact mean m^2 + P of the predicted measurement. */
zVec sqr_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  return zVecZero( dx );
}

zVec sqr_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, zSqr( zVecElemNC(x,0) ) );
  return y;
}

const dzNLinCom sqr_com = { sqr_f, sqr_h, NULL, NULL };

void assert_mean(void)
{
  dzUKF ukf;
  zVec y;
  double m, p, yhat_expected;
  int k;
  bool result = true;

  dzUKFAlloc( &ukf, &sqr_com, NULL, 1, 0, 1 );
  y = zVecAlloc( 1 );
  for( k=0; k<100; k++ ){
    m = zRandF( -2, 2 );
    p = zRandF( 0.1, 2 );
    zMatSetElemNC( dzUKFInitCov(&ukf), 0, 0, p );
    dzUKFReset( &ukf );
    zVecSetElemNC( dzUKFState(&ukf), 0, m );
    zVecSetElemNC( y, 0, zRandF( 0, 4 ) );
    yhat_expected = m*m + p;
    if( !dzUKFCorrect( &ukf, 0, NULL, y ) ||
        !zIsTol( zVecElemNC(ukf._yhat,0) - yhat_expected, 1.0e-12 * yhat_expected ) ){
      eprintf( "m=%g, P=%g: predicted measurement = %.15g, expected %.15g\n", m, p, zVecElemNC(ukf._yhat,0), yhat_expected );
      result = false;
    }
  }
  zAssert( dzUKFCorrect (mean of a quadratic measurement), result );
  dzUKFDestroy( &ukf );
  zVecFree( y );
}

/* a damped pendulum driven by a torque, of which the horizontal position of the bob is measured. */
#define PEND_A 9.8 /* gravity / length */
#define PEND_C 0.3 /* damping */

zVec pend_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  zVecSetElemNC( dx, 0, zVecElemNC(x,1) );
  zVecSetElemNC( dx, 1, -PEND_A * sin( zVecElemNC(x,0) ) - PEND_C * zVecElemNC(x,1) + zVecElemNC(u,0) );
  return dx;
}

zVec pend_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, sin( zVecElemNC(x,0) ) );
  return y;
}

const dzNLinCom pend_com = { pend_f, pend_h, NULL, NULL };

void create_pend_ukf(dzUKF *ukf, double q, double r, double p0)
{
  dzUKFAlloc( ukf, &pend_com, NULL, 2, 1, 1 );
  zMatSetElemNC( dzUKFProcNoiseCov(ukf), 1, 1, q );
  zMatSetElemNC( dzUKFMeasNoiseCov(ukf), 0, 0, r );
  zMatSetElemNC( dzUKFInitCov(ukf), 0, 0, p0 );
  zMatSetElemNC( dzUKFInitCov(ukf), 1, 1, p0 );
  dzUKFReset( ukf );
}

/* a time-varying system without input dx/dt = cos t, y = x + t, which is exactly measured. */
zVec tv_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  zVecSetElemNC( dx, 0, cos( t ) );
  return dx;
}

zVec tv_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, zVecElemNC(x,0) + t );
  return y;
}

const dzNLinCom tv_com = { tv_f, tv_h, NULL, NULL };

void assert_time(void)
{
  dzUKF ukf;
  zVec y;
  double t, err = 0;
  int i;
  bool result_corr = true;

  dzUKFAlloc( &ukf, &tv_com, NULL, 1, 0, 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    t = ( i + 1 ) * DT;
    zVecSetElemNC( y, 0, sin( t ) + t );
    if( !dzUKFUpdate( &ukf, i*DT, NULL, y, DT ) ) result_corr = false;
    err = zMax( err, fabs( zVecElemNC(dzUKFState(&ukf),0) - sin( t ) ) );
  }
  if( err > 1.0e-10 ) eprintf( "error from the true state = %g\n", err );
  zAssert( dzUKFUpdate (time-varying system without input), result_corr && err <= 1.0e-10 );
  dzUKFDestroy( &ukf );
  zVecFree( y );
}

/* the normalized estimation error squared (NEES) averaged over Monte Carlo runs is close to the
 * dimension of the state if the filter is consistent with the plant, while the unscented Kalman filter
 * is approximately consistent. The plant is simulated by Euler-Maruyama method with substeps. */
#define N_RUN 400
#define N_NEES_STEP 300
#define N_SUBSTEP 20
#define NEES_Q 0.5
#define NEES_R 0.01
#define NEES_P0 0.01
#define NEES_TH0 0.5
void assert_nees(void)
{
  dzUKF ukf;
  zVec x, dx, u, y, e, pe;
  zMat pinv;
  double h, nees = 0;
  int run, i, k;
  bool result;

  create_pend_ukf( &ukf, NEES_Q, NEES_R, NEES_P0 );
  x = zVecAlloc( 2 );
  dx = zVecAlloc( 2 );
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  e = zVecAlloc( 2 );
  pe = zVecAlloc( 2 );
  pinv = zMatAllocSqr( 2 );
  h = DT / N_SUBSTEP;
  for( run=0; run<N_RUN; run++ ){
    dzUKFReset( &ukf );
    zVecSetElemNC( dzUKFState(&ukf), 0, NEES_TH0 );
    zVecSetElemList( x, /* the initial state distributed with the initial covariance */
      NEES_TH0 + sqrt( NEES_P0 ) * zRandND( NULL, 0, 1 ), sqrt( NEES_P0 ) * zRandND( NULL, 0, 1 ) );
    for( i=0; i<N_NEES_STEP; i++ ){
      zVecSetElemNC( u, 0, sin( i*DT ) );
      for( k=0; k<N_SUBSTEP; k++ ){
        pend_f( 0, x, u, NULL, dx );
        zVecCatNCDRC( x, h, dx );
        zVecElemNC(x,1) += sqrt( NEES_Q * h ) * zRandND( NULL, 0, 1 );
      }
      zVecSetElemNC( y, 0, sin( zVecElemNC(x,0) ) + sqrt( NEES_R ) * zRandND( NULL, 0, 1 ) );
      dzUKFUpdate( &ukf, i*DT, u, y, DT );
      zVecSub( x, dzUKFState(&ukf), e );
      zMatInv( dzUKFCov(&ukf), pinv );
      zMulMatVec( pinv, e, pe );
      nees += zVecInnerProd( e, pe );
    }
  }
  nees /= N_RUN * N_NEES_STEP;
  result = fabs( nees - 2 ) < 0.2;
  if( !result ) eprintf( "averaged NEES = %g (expected 2)\n", nees );
  zAssert( dzUKFUpdate (consistency by NEES), result );
  dzUKFDestroy( &ukf );
  zVecFreeAtOnce( 6, x, dx, u, y, e, pe );
  zMatFree( pinv );
}

/* failures of the prediction and the correction leave the estimate unchanged. */
void assert_fail(void)
{
  dzUKF ukf;
  zVec u, y, x;
  zMat p;
  bool result_pd, result_innov, result_gate;

  u = zVecAlloc( 1 );
  y = zVecCreateList( 1, 0.5 );
  /* indefinite covariance */
  create_pend_ukf( &ukf, 0, 0.01, 1 );
  zMatSetElemNC( dzUKFCov(&ukf), 1, 1, -1 );
  zVecSetElemNC( dzUKFState(&ukf), 0, 1.0 );
  x = zVecClone( dzUKFState(&ukf) );
  p = zMatClone( dzUKFCov(&ukf) );
  eprintf( "(error messages about the covariance of the estimation error are expected to follow.)\n" );
  result_pd = !dzUKFPredict( &ukf, 0, u, DT ) && !dzUKFCorrect( &ukf, 0, u, y ) && !dzUKFUpdate( &ukf, 0, u, y, DT ) &&
    zVecEqual( dzUKFState(&ukf), x, 0 ) && zMatEqual( dzUKFCov(&ukf), p, 0 );
  dzUKFDestroy( &ukf );
  zVecFree( x );
  zMatFree( p );
  /* singular covariance of the innovation */
  create_pend_ukf( &ukf, 0, 0, 0 );
  zVecSetElemNC( dzUKFState(&ukf), 0, 1.0 );
  x = zVecClone( dzUKFState(&ukf) );
  eprintf( "(an error message about the covariance of the innovation is expected to follow.)\n" );
  result_innov = !dzUKFCorrect( &ukf, 0, u, y ) && zVecEqual( dzUKFState(&ukf), x, 0 ) && zMatIsTiny( dzUKFCov(&ukf) );
  dzUKFDestroy( &ukf );
  zVecFree( x );
  /* a measurement rejected by the gate */
  create_pend_ukf( &ukf, 0, 0.01, 0.01 );
  dzUKFGate(&ukf) = 6.63;
  x = zVecClone( dzUKFState(&ukf) );
  p = zMatClone( dzUKFCov(&ukf) );
  zVecSetElemNC( y, 0, 0.9 ); /* far from the predicted measurement sin 0 = 0 */
  result_gate = !dzUKFCorrect( &ukf, 0, u, y ) && dzUKFNIS(&ukf) > 6.63 &&
    zVecEqual( dzUKFState(&ukf), x, 0 ) && zMatEqual( dzUKFCov(&ukf), p, 0 );
  zVecSetElemNC( y, 0, 0.05 );
  result_gate = result_gate && dzUKFCorrect( &ukf, 0, u, y ) && dzUKFNIS(&ukf) < 6.63;
  dzUKFDestroy( &ukf );
  zVecFree( x );
  zMatFree( p );
  zAssert( dzUKFPredict + dzUKFCorrect (indefinite covariance), result_pd );
  zAssert( dzUKFCorrect (gate of the normalized innovation squared), result_gate );
  zAssert( dzUKFCorrect (singular covariance of the innovation), result_innov );
  zVecFreeAtOnce( 2, u, y );
}

bool ukf_is_cleared(dzUKF *ukf)
{
  return !dzUKFNLin(ukf)->com && !dzUKFState(ukf) && !dzUKFCov(ukf) && !ukf->_xp && !ukf->_l && !ukf->_ys && !ukf->_index ? true : false;
}

void assert_alloc(void)
{
  dzUKF ukf;
  zMat ident;
  dzNLinCom nofunc = { pend_f, NULL, NULL, NULL };
  bool result_default, result_noinput, result_invalid, result_param;

  ident = zMatAllocSqr( 2 );
  zMatIdent( ident );
  result_default = dzUKFAlloc( &ukf, &pend_com, NULL, 2, 1, 1 ) &&
    zVecIsTiny( dzUKFState(&ukf) ) && zMatEqual( dzUKFCov(&ukf), ident, 0 ) &&
    zMatEqual( dzUKFInitCov(&ukf), ident, 0 ) && zMatIsTiny( dzUKFProcNoiseCov(&ukf) ) &&
    zMatRowSizeNC(dzUKFMeasNoiseCov(&ukf)) == 1 && zMatElemNC(dzUKFMeasNoiseCov(&ukf),0,0) == 1 &&
    dzUKFDim(&ukf) == 2 && dzUKFInputSize(&ukf) == 1 && dzUKFMeasSize(&ukf) == 1 &&
    dzUKFAlpha(&ukf) == 1 && dzUKFBeta(&ukf) == 2 && dzUKFKappa(&ukf) == 0;
  eprintf( "(error messages about invalid parameters are expected to follow.)\n" );
  result_param = !dzUKFSetParam( &ukf, 0, 2, 0 ) && !dzUKFSetParam( &ukf, 1, 2, -2 ) &&
    dzUKFAlpha(&ukf) == 1 && dzUKFBeta(&ukf) == 2 && dzUKFKappa(&ukf) == 0 &&
    dzUKFSetParam( &ukf, 0.5, 0, 1 ) && dzUKFAlpha(&ukf) == 0.5 && dzUKFBeta(&ukf) == 0 && dzUKFKappa(&ukf) == 1;
  dzUKFDestroy( &ukf );
  result_default = result_default && ukf_is_cleared( &ukf );
  result_noinput = dzUKFAlloc( &ukf, &tv_com, NULL, 1, 0, 1 ) && dzUKFInputSize(&ukf) == 0;
  dzUKFDestroy( &ukf );
  eprintf( "(error messages about invalid sizes and lacking methods are expected to follow.)\n" );
  result_invalid =
    !dzUKFAlloc( &ukf, &pend_com, NULL, 0, 1, 1 ) && ukf_is_cleared( &ukf ) &&
    !dzUKFAlloc( &ukf, &pend_com, NULL, 2, -1, 1 ) && ukf_is_cleared( &ukf ) &&
    !dzUKFAlloc( &ukf, &pend_com, NULL, 2, 1, 0 ) && ukf_is_cleared( &ukf ) &&
    !dzUKFAlloc( &ukf, &nofunc, NULL, 2, 1, 1 ) && ukf_is_cleared( &ukf ) &&
    !dzUKFAlloc( &ukf, NULL, NULL, 2, 1, 1 ) && ukf_is_cleared( &ukf );
  zAssert( dzUKFAlloc + dzUKFDestroy, result_default && result_noinput );
  zAssert( dzUKFSetParam, result_param );
  zAssert( dzUKFAlloc (invalid arguments), result_invalid );
  zMatFree( ident );
}

void assert_sys_update(void)
{
  dzSys sys;
  dzUKF ukf;
  zVec u, y;
  double in[2];
  int i, j;
  bool result = true, result_refresh, result_type, result_null;

  dzSysUKFAlloc( &sys, &pend_com, NULL, 2, 1, 1 );
  create_pend_ukf( &ukf, 0.5, 0.01, 1.0 );
  zMatSetElemNC( dzUKFProcNoiseCov(dzSysUKF(&sys)), 1, 1, 0.5 );
  zMatSetElemNC( dzUKFMeasNoiseCov(dzSysUKF(&sys)), 0, 0, 0.01 );
  for( j=0; j<2; j++ ) dzSysInputPtr(&sys,j) = &in[j];
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    for( j=0; j<2; j++ ) in[j] = zRandF( -1, 1 );
    zVecSetElemList( u, in[0] );
    zVecSetElemList( y, in[1] );
    dzUKFUpdate( &ukf, i*DT, u, y, DT );
    if( !zVecEqual( dzSysUpdate( &sys, DT ), dzUKFState(&ukf), 0 ) ) result = false;
  }
  result = result && zIsTol( dzSysUKFTime(&sys) - N_STEP*DT, zTOL );
  dzSysRefresh( &sys );
  result_refresh = zVecIsTiny( dzSysOutput(&sys) ) && zVecIsTiny( dzUKFState(dzSysUKF(&sys)) ) &&
                   zMatEqual( dzUKFCov(dzSysUKF(&sys)), dzUKFInitCov(dzSysUKF(&sys)), 0 ) &&
                   dzSysUKFTime(&sys) == 0;
  result_type = strcmp( sys.com->typestr, "UKF" ) == 0;
  zAssert( dzSysUKFAlloc + dzSysUpdate, result && result_type );
  zAssert( dzSysRefresh (unscented Kalman filter), result_refresh );
  dzSysDestroy( &sys );
  dzUKFDestroy( &ukf );
  zVecFree( u );
  zVecFree( y );
  eprintf( "(an error message about lacking methods is expected to follow.)\n" );
  result_null = !dzSysUKFAlloc( &sys, NULL, NULL, 2, 1, 1 ) && !sys.prp && dzSysInputNum(&sys) == 0 && !dzSysOutput(&sys);
  zAssert( dzSysUKFAlloc (invalid arguments), result_null );
}

int main(void)
{
  zRandInit();
  assert_linear();
  assert_mean();
  assert_time();
  assert_nees();
  assert_fail();
  assert_alloc();
  assert_sys_update();
  return EXIT_SUCCESS;
}
