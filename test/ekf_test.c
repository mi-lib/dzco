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

zMat lin_fx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  return zMatCopyNC( ((dzLin *)util)->a, jac );
}

zMat lin_hx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  return zMatCopyNC( ((dzLin *)util)->c, jac );
}

const dzNLinCom lin_com = { lin_f, lin_h, lin_fx, lin_hx };
const dzNLinCom lin_com_num = { lin_f, lin_h, NULL, NULL };

/* a symmetric positive definite matrix L L^T + eps I */
void rand_pd(zMat m, double eps)
{
  zMat l;
  int i;

  l = zMatAllocSqr( zMatRowSizeNC(m) );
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

/* an extended Kalman filter of a linear system is compared with a Kalman filter. */
#define N_STEP 1000
void assert_linear(void)
{
  dzKF kf;
  dzEKF ekf, ekf_num;
  zVec u, y;
  double err = 0, err_num = 0, e;
  int i, j;
  bool result_corr = true;

  dzKFAlloc( &kf, 3, 2, 2 );
  zMatRandUniform( dzKFLin(&kf)->a, -3, 3 );
  for( i=0; i<3; i++ ) zMatElemNC(dzKFLin(&kf)->a,i,i) -= 3;
  zMatRandUniform( dzKFLin(&kf)->b, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->c, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->d, -1, 1 );
  rand_pd( dzKFProcNoiseCov(&kf), 0 );
  rand_pd( dzKFMeasNoiseCov(&kf), 0.1 );
  rand_pd( dzKFInitCov(&kf), 0.1 );
  dzKFReset( &kf );
  zVecRandUniform( dzKFState(&kf), -1, 1 );
  dzEKFAlloc( &ekf, &lin_com, dzKFLin(&kf), 3, 2, 2 );
  dzEKFAlloc( &ekf_num, &lin_com_num, dzKFLin(&kf), 3, 2, 2 );
  zMatCopy( dzKFProcNoiseCov(&kf), dzEKFProcNoiseCov(&ekf) );
  zMatCopy( dzKFMeasNoiseCov(&kf), dzEKFMeasNoiseCov(&ekf) );
  zMatCopy( dzKFInitCov(&kf), dzEKFInitCov(&ekf) );
  zMatCopy( dzKFProcNoiseCov(&kf), dzEKFProcNoiseCov(&ekf_num) );
  zMatCopy( dzKFMeasNoiseCov(&kf), dzEKFMeasNoiseCov(&ekf_num) );
  zMatCopy( dzKFInitCov(&kf), dzEKFInitCov(&ekf_num) );
  dzEKFReset( &ekf );
  dzEKFReset( &ekf_num );
  zVecCopy( dzKFState(&kf), dzEKFState(&ekf) );
  zVecCopy( dzKFState(&kf), dzEKFState(&ekf_num) );
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  for( i=0; i<N_STEP; i++ ){
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    for( j=0; j<2; j++ ){ /* a part of the measurement randomly selected */
      if( zRandI( 0, 1 ) ){
        dzKFMeasEnable( &kf, j );
        dzEKFMeasEnable( &ekf, j );
        dzEKFMeasEnable( &ekf_num, j );
      } else{
        dzKFMeasDisable( &kf, j );
        dzEKFMeasDisable( &ekf, j );
        dzEKFMeasDisable( &ekf_num, j );
      }
    }
    if( !dzKFUpdate( &kf, u, y, DT ) ||
        !dzEKFUpdate( &ekf, i*DT, u, y, DT ) ||
        !dzEKFUpdate( &ekf_num, i*DT, u, y, DT ) ) result_corr = false;
    if( ( e = vec_dist_rel( dzEKFState(&ekf), dzKFState(&kf) ) ) > err ) err = e;
    if( ( e = mat_dist_rel( dzEKFCov(&ekf), dzKFCov(&kf) ) ) > err ) err = e;
    if( ( e = vec_dist_rel( dzEKFInnov(&ekf), dzKFInnov(&kf) ) ) > err ) err = e;
    if( ( e = mat_dist_rel( dzEKFInnovCov(&ekf), dzKFInnovCov(&kf) ) ) > err ) err = e;
    if( ( e = fabs( dzEKFNIS(&ekf) - dzKFNIS(&kf) ) / ( 1 + dzKFNIS(&kf) ) ) > err ) err = e;
    if( ( e = vec_dist_rel( dzEKFState(&ekf_num), dzKFState(&kf) ) ) > err_num ) err_num = e;
    if( ( e = mat_dist_rel( dzEKFCov(&ekf_num), dzKFCov(&kf) ) ) > err_num ) err_num = e;
  }
  if( err > 1.0e-10 ) eprintf( "difference from the Kalman filter = %g\n", err );
  if( err_num > 1.0e-8 ) eprintf( "difference from the Kalman filter (numerical Jacobian) = %g\n", err_num );
  zAssert( dzEKFUpdate (linear system with measurement masks), result_corr && err <= 1.0e-10 );
  zAssert( dzEKFUpdate (linear system with numerical Jacobian matrices), result_corr && err_num <= 1.0e-8 );
  dzKFDestroy( &kf );
  dzEKFDestroy( &ekf );
  dzEKFDestroy( &ekf_num );
  zVecFree( u );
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

zMat pend_fx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  zMatSetElemNC( jac, 0, 0, 0 );
  zMatSetElemNC( jac, 0, 1, 1 );
  zMatSetElemNC( jac, 1, 0, -PEND_A * cos( zVecElemNC(x,0) ) );
  zMatSetElemNC( jac, 1, 1, -PEND_C );
  return jac;
}

zMat pend_hx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  zMatSetElemNC( jac, 0, 0, cos( zVecElemNC(x,0) ) );
  zMatSetElemNC( jac, 0, 1, 0 );
  return jac;
}

const dzNLinCom pend_com = { pend_f, pend_h, pend_fx, pend_hx };
const dzNLinCom pend_com_num = { pend_f, pend_h, NULL, NULL };

void create_pend_ekf(dzEKF *ekf, const dzNLinCom *com, double q, double r, double p0)
{
  dzEKFAlloc( ekf, com, NULL, 2, 1, 1 );
  zMatSetElemNC( dzEKFProcNoiseCov(ekf), 1, 1, q );
  zMatSetElemNC( dzEKFMeasNoiseCov(ekf), 0, 0, r );
  zMatSetElemNC( dzEKFInitCov(ekf), 0, 0, p0 );
  zMatSetElemNC( dzEKFInitCov(ekf), 1, 1, p0 );
  dzEKFReset( ekf );
}

/* the Jacobian matrices given are compared with the numerical ones. */
void assert_jacobi(void)
{
  dzEKF ekf, ekf_num;
  zVec u, y;
  double err = 0, e;
  int i;

  create_pend_ekf( &ekf, &pend_com, 0.5, 0.01, 0.1 );
  create_pend_ekf( &ekf_num, &pend_com_num, 0.5, 0.01, 0.1 );
  zVecSetElemList( dzEKFState(&ekf), 1.0, 0.0 );
  zVecSetElemList( dzEKFState(&ekf_num), 1.0, 0.0 );
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    zVecSetElemNC( u, 0, zRandF( -1, 1 ) );
    zVecSetElemNC( y, 0, sin( 1.2 * cos( 3 * i * DT ) ) + zRandF( -0.1, 0.1 ) );
    dzEKFUpdate( &ekf, i*DT, u, y, DT );
    dzEKFUpdate( &ekf_num, i*DT, u, y, DT );
    if( ( e = vec_dist_rel( dzEKFState(&ekf_num), dzEKFState(&ekf) ) ) > err ) err = e;
    if( ( e = mat_dist_rel( dzEKFCov(&ekf_num), dzEKFCov(&ekf) ) ) > err ) err = e;
  }
  if( err > 1.0e-7 ) eprintf( "difference between the Jacobian matrices given and numerical ones = %g\n", err );
  zAssert( dzEKFUpdate (numerical Jacobian matrices), err <= 1.0e-7 );
  dzEKFDestroy( &ekf );
  dzEKFDestroy( &ekf_num );
  zVecFree( u );
  zVecFree( y );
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
  dzEKF ekf;
  zVec y;
  double t, err = 0;
  int i;
  bool result_corr = true;

  dzEKFAlloc( &ekf, &tv_com, NULL, 1, 0, 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    t = ( i + 1 ) * DT;
    zVecSetElemNC( y, 0, sin( t ) + t );
    if( !dzEKFUpdate( &ekf, i*DT, NULL, y, DT ) ) result_corr = false;
    err = zMax( err, fabs( zVecElemNC(dzEKFState(&ekf),0) - sin( t ) ) );
  }
  if( err > 1.0e-10 ) eprintf( "error from the true state = %g\n", err );
  zAssert( dzEKFUpdate (time-varying system without input), result_corr && err <= 1.0e-10 );
  dzEKFDestroy( &ekf );
  zVecFree( y );
}

/* the normalized estimation error squared (NEES) averaged over Monte Carlo runs is close to the
 * dimension of the state if the filter is consistent with the plant, while the extended Kalman filter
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
  dzEKF ekf;
  zVec x, dx, u, y, e, pe;
  zMat pinv;
  double h, nees = 0;
  int run, i, k;
  bool result;

  create_pend_ekf( &ekf, &pend_com, NEES_Q, NEES_R, NEES_P0 );
  x = zVecAlloc( 2 );
  dx = zVecAlloc( 2 );
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  e = zVecAlloc( 2 );
  pe = zVecAlloc( 2 );
  pinv = zMatAllocSqr( 2 );
  h = DT / N_SUBSTEP;
  for( run=0; run<N_RUN; run++ ){
    dzEKFReset( &ekf );
    zVecSetElemNC( dzEKFState(&ekf), 0, NEES_TH0 );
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
      dzEKFUpdate( &ekf, i*DT, u, y, DT );
      zVecSub( x, dzEKFState(&ekf), e );
      zMatInv( dzEKFCov(&ekf), pinv );
      zMulMatVec( pinv, e, pe );
      nees += zVecInnerProd( e, pe );
    }
  }
  nees /= N_RUN * N_NEES_STEP;
  result = fabs( nees - 2 ) < 0.2;
  if( !result ) eprintf( "averaged NEES = %g (expected 2)\n", nees );
  zAssert( dzEKFUpdate (consistency by NEES), result );
  dzEKFDestroy( &ekf );
  zVecFreeAtOnce( 6, x, dx, u, y, e, pe );
  zMatFree( pinv );
}

void assert_correct_fail(void)
{
  dzEKF ekf;
  zVec u, y, x;
  bool result;

  create_pend_ekf( &ekf, &pend_com, 0, 0, 0 );
  zVecSetElemNC( dzEKFState(&ekf), 0, 1.0 );
  u = zVecAlloc( 1 );
  y = zVecCreateList( 1, 0.5 );
  x = zVecClone( dzEKFState(&ekf) );
  eprintf( "(an error message about the covariance of the innovation is expected to follow.)\n" );
  result = !dzEKFCorrect( &ekf, 0, u, y ) && zVecEqual( dzEKFState(&ekf), x, zTOL ) && zMatIsTiny( dzEKFCov(&ekf) );
  zAssert( dzEKFCorrect (singular covariance of the innovation), result );
  dzEKFDestroy( &ekf );
  zVecFreeAtOnce( 3, u, y, x );
}

bool ekf_is_cleared(dzEKF *ekf)
{
  return !dzEKFNLin(ekf)->com && !dzEKFState(ekf) && !dzEKFCov(ekf) && !ekf->_xp && !ekf->_f && !ekf->_h ? true : false;
}

void assert_alloc(void)
{
  dzEKF ekf;
  zMat ident;
  dzNLinCom nofunc = { pend_f, NULL, NULL, NULL };
  bool result_default, result_noinput, result_invalid;

  ident = zMatAllocSqr( 2 );
  zMatIdent( ident );
  result_default = dzEKFAlloc( &ekf, &pend_com, NULL, 2, 1, 1 ) &&
    zVecIsTiny( dzEKFState(&ekf) ) && zMatEqual( dzEKFCov(&ekf), ident, 0 ) &&
    zMatEqual( dzEKFInitCov(&ekf), ident, 0 ) && zMatIsTiny( dzEKFProcNoiseCov(&ekf) ) &&
    zMatRowSizeNC(dzEKFMeasNoiseCov(&ekf)) == 1 && zMatElemNC(dzEKFMeasNoiseCov(&ekf),0,0) == 1 &&
    dzEKFDim(&ekf) == 2 && dzEKFInputSize(&ekf) == 1 && dzEKFMeasSize(&ekf) == 1;
  dzEKFDestroy( &ekf );
  result_default = result_default && ekf_is_cleared( &ekf );
  result_noinput = dzEKFAlloc( &ekf, &tv_com, NULL, 1, 0, 1 ) && dzEKFInputSize(&ekf) == 0;
  dzEKFDestroy( &ekf );
  eprintf( "(error messages about invalid sizes and lacking methods are expected to follow.)\n" );
  result_invalid =
    !dzEKFAlloc( &ekf, &pend_com, NULL, 0, 1, 1 ) && ekf_is_cleared( &ekf ) &&
    !dzEKFAlloc( &ekf, &pend_com, NULL, 2, -1, 1 ) && ekf_is_cleared( &ekf ) &&
    !dzEKFAlloc( &ekf, &pend_com, NULL, 2, 1, 0 ) && ekf_is_cleared( &ekf ) &&
    !dzEKFAlloc( &ekf, &nofunc, NULL, 2, 1, 1 ) && ekf_is_cleared( &ekf ) &&
    !dzEKFAlloc( &ekf, NULL, NULL, 2, 1, 1 ) && ekf_is_cleared( &ekf );
  zAssert( dzEKFAlloc + dzEKFDestroy, result_default && result_noinput );
  zAssert( dzEKFAlloc (invalid arguments), result_invalid );
  zMatFree( ident );
}

void assert_sys_update(void)
{
  dzSys sys;
  dzEKF ekf;
  zVec u, y;
  double in[2];
  int i, j;
  bool result = true, result_refresh, result_type, result_null;

  dzSysEKFAlloc( &sys, &pend_com, NULL, 2, 1, 1 );
  create_pend_ekf( &ekf, &pend_com, 0.5, 0.01, 1.0 );
  zMatSetElemNC( dzEKFProcNoiseCov(dzSysEKF(&sys)), 1, 1, 0.5 );
  zMatSetElemNC( dzEKFMeasNoiseCov(dzSysEKF(&sys)), 0, 0, 0.01 );
  for( j=0; j<2; j++ ) dzSysInputPtr(&sys,j) = &in[j];
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    for( j=0; j<2; j++ ) in[j] = zRandF( -1, 1 );
    zVecSetElemList( u, in[0] );
    zVecSetElemList( y, in[1] );
    dzEKFUpdate( &ekf, i*DT, u, y, DT );
    if( !zVecEqual( dzSysUpdate( &sys, DT ), dzEKFState(&ekf), 0 ) ) result = false;
  }
  result = result && zIsTol( dzSysEKFTime(&sys) - N_STEP*DT, zTOL );
  dzSysRefresh( &sys );
  result_refresh = zVecIsTiny( dzSysOutput(&sys) ) && zVecIsTiny( dzEKFState(dzSysEKF(&sys)) ) &&
                   zMatEqual( dzEKFCov(dzSysEKF(&sys)), dzEKFInitCov(dzSysEKF(&sys)), 0 ) &&
                   dzSysEKFTime(&sys) == 0;
  result_type = strcmp( sys.com->typestr, "EKF" ) == 0;
  zAssert( dzSysEKFAlloc + dzSysUpdate, result && result_type );
  zAssert( dzSysRefresh (extended Kalman filter), result_refresh );
  dzSysDestroy( &sys );
  dzEKFDestroy( &ekf );
  zVecFree( u );
  zVecFree( y );
  eprintf( "(an error message about lacking methods is expected to follow.)\n" );
  result_null = !dzSysEKFAlloc( &sys, NULL, NULL, 2, 1, 1 ) && !sys.prp && dzSysInputNum(&sys) == 0 && !dzSysOutput(&sys);
  zAssert( dzSysEKFAlloc (invalid arguments), result_null );
}

int main(void)
{
  zRandInit();
  assert_linear();
  assert_jacobi();
  assert_time();
  assert_nees();
  assert_correct_fail();
  assert_alloc();
  assert_sys_update();
  return EXIT_SUCCESS;
}
