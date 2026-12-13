#include <dzco/dz_sys.h>

#define DT 0.01
#define ZTKFILE "kf_test.ztk"

/* the steady-state covariance after the correction of a scalar continuous-discrete Kalman filter of
 * dx/dt = a x + w, y = x + v, where the intensity of w is q and the variance of v is r. The prediction
 * of the covariance dP/dt = 2 a P + q over a step dt maps P to g(P) = alpha P + beta, and the correction
 * maps g to g r / ( g + r ). Hence, the steady state satisfies
 *  alpha P^2 + ( beta + r - alpha r ) P - beta r = 0.
 * Since any four-stage Runge-Kutta method of the fourth order, including Runge-Kutta-Gill's method,
 * integrates a linear differential equation exactly as the fourth-order Taylor polynomial, alpha and
 * beta are those polynomials of exp(2 a dt) and q ( exp(2 a dt) - 1 ) / ( 2 a ) with respect to
 * z = 2 a dt. */
double scalar_steady_cov(double a, double q, double r, double dt)
{
  double z, alpha, beta, c;

  z = 2 * a * dt;
  alpha = 1 + z * ( 1 + z * ( 1.0/2 + z * ( 1.0/6 + z / 24 ) ) );
  beta = q * dt * ( 1 + z * ( 1.0/2 + z * ( 1.0/6 + z / 24 ) ) );
  c = beta + r - alpha * r;
  return ( -c + sqrt( c*c + 4 * alpha * beta * r ) ) / ( 2 * alpha );
}

bool create_scalar_kf(dzKF *kf, double a, double q, double r)
{
  if( !dzKFAlloc( kf, 1, 1, 1 ) ) return false;
  zMatSetElemNC( dzKFLin(kf)->a, 0, 0, a );
  zMatSetElemNC( dzKFLin(kf)->b, 0, 0, 1 );
  zMatSetElemNC( dzKFLin(kf)->c, 0, 0, 1 );
  zMatSetElemNC( dzKFProcNoiseCov(kf), 0, 0, q );
  zMatSetElemNC( dzKFMeasNoiseCov(kf), 0, 0, r );
  return true;
}

#define N_SCALAR 100
#define N_STEP 3000

void assert_scalar_steady(void)
{
  dzKF kf;
  zVec u, y;
  double a, q, r, p;
  int i, k;
  bool result = true;

  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  for( k=0; k<N_SCALAR; k++ ){
    a = zRandF( -5, 2 );
    q = zRandF( 0.1, 10 );
    r = zRandF( 0.1, 10 );
    create_scalar_kf( &kf, a, q, r );
    for( i=0; i<N_STEP; i++ ){
      zVecSetElemNC( u, 0, zRandF(-1,1) );
      zVecSetElemNC( y, 0, zRandF(-1,1) );
      if( !dzKFUpdate( &kf, u, y, DT ) ) result = false;
    }
    p = scalar_steady_cov( a, q, r, DT );
    if( !zIsTol( zMatElemNC(dzKFCov(&kf),0,0) - p, 1.0e-10 * p ) ){
      eprintf( "a=%g, q=%g, r=%g: P=%.15g, expected %.15g\n", a, q, r, zMatElemNC(dzKFCov(&kf),0,0), p );
      result = false;
    }
    /* the gain is P^- / ( P^- + r ) = P / r at the steady state */
    if( !zIsTol( zMatElemNC(dzKFGain(&kf),0,0) - p / r, 1.0e-10 * p / r ) ) result = false;
    dzKFDestroy( &kf );
  }
  zVecFree( u );
  zVecFree( y );
  zAssert( dzKFUpdate (steady-state covariance of scalar systems), result );
}

/* a filter of a system decoupled into two scalar systems is compared with those of the scalar systems. */
void assert_mimo_decoupled(void)
{
  dzKF kf, kfs[2];
  zVec u, y, us, ys;
  double a, q, r;
  int i, j, k;
  bool result = true;

  dzKFAlloc( &kf, 2, 2, 2 );
  for( k=0; k<2; k++ ){
    a = zRandF( -5, 2 );
    q = zRandF( 0.1, 10 );
    r = zRandF( 0.1, 10 );
    create_scalar_kf( &kfs[k], a, q, r );
    zMatSetElemNC( dzKFInitCov(&kfs[k]), 0, 0, zRandF( 0.1, 10 ) );
    dzKFReset( &kfs[k] );
    zVecSetElemNC( dzKFState(&kfs[k]), 0, zRandF( -1, 1 ) );
    zMatSetElemNC( dzKFLin(&kf)->a, k, k, a );
    zMatSetElemNC( dzKFLin(&kf)->b, k, k, 1 );
    zMatSetElemNC( dzKFLin(&kf)->c, k, k, 1 );
    zMatSetElemNC( dzKFProcNoiseCov(&kf), k, k, q );
    zMatSetElemNC( dzKFMeasNoiseCov(&kf), k, k, r );
    zMatSetElemNC( dzKFInitCov(&kf), k, k, zMatElemNC(dzKFInitCov(&kfs[k]),0,0) );
  }
  dzKFReset( &kf );
  for( k=0; k<2; k++ )
    zVecSetElemNC( dzKFState(&kf), k, zVecElemNC(dzKFState(&kfs[k]),0) );
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  us = zVecAlloc( 1 );
  ys = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    dzKFUpdate( &kf, u, y, DT );
    for( k=0; k<2; k++ ){
      zVecSetElemNC( us, 0, zVecElemNC(u,k) );
      zVecSetElemNC( ys, 0, zVecElemNC(y,k) );
      dzKFUpdate( &kfs[k], us, ys, DT );
      if( !zIsTol( zVecElemNC(dzKFState(&kf),k) - zVecElemNC(dzKFState(&kfs[k]),0), 1.0e-10 ) ||
          !zIsTol( zMatElemNC(dzKFCov(&kf),k,k) - zMatElemNC(dzKFCov(&kfs[k]),0,0), 1.0e-10 ) )
        result = false;
      for( j=0; j<2; j++ ) /* no correlation */
        if( j != k && !zIsTiny( zMatElemNC(dzKFCov(&kf),k,j) ) ) result = false;
    }
  }
  zAssert( dzKFUpdate (multiple-input multiple-output), result );
  dzKFDestroy( &kf );
  dzKFDestroy( &kfs[0] );
  dzKFDestroy( &kfs[1] );
  zVecFreeAtOnce( 4, u, y, us, ys );
}

/* a random symmetric positive-semidefinite matrix M M^T. */
void rand_psd(zMat m, double min, double max)
{
  zMat a;

  a = zMatAllocSqr( zMatRowSizeNC(m) );
  zMatRandUniform( a, min, max );
  zMulMatMatTNC( a, a, m );
  zMatFree( a );
}

/* the covariance stays symmetric and positive semidefinite. */
void assert_cov_property(void)
{
  dzKF kf;
  zMat l;
  zVec u, y;
  zIndex index;
  int i;
  bool result = true;

  dzKFAlloc( &kf, 4, 2, 2 );
  zMatRandUniform( dzKFLin(&kf)->a, -3, 3 );
  zMatRandUniform( dzKFLin(&kf)->b, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->c, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->d, -1, 1 );
  rand_psd( dzKFProcNoiseCov(&kf), -1, 1 );
  rand_psd( dzKFMeasNoiseCov(&kf), -1, 1 );
  for( i=0; i<2; i++ ) zMatElemNC(dzKFMeasNoiseCov(&kf),i,i) += 0.1; /* positive definite */
  rand_psd( dzKFInitCov(&kf), -1, 1 );
  dzKFReset( &kf );
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  l = zMatAllocSqr( 4 );
  index = zIndexCreate( 4 );
  for( i=0; i<N_STEP; i++ ){
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    if( !dzKFUpdate( &kf, u, y, DT ) ||
        !zMatIsSymmetric( dzKFCov(&kf) ) ){
      result = false;
      break;
    }
    zMatColResize( l, 4 );
    if( zMatDecompCholesky( dzKFCov(&kf), l, index ) < 0 ){ /* not positive semidefinite */
      result = false;
      break;
    }
  }
  zAssert( dzKFUpdate (symmetric and positive semidefinite covariance), result );
  dzKFDestroy( &kf );
  zVecFree( u );
  zVecFree( y );
  zMatFree( l );
  zIndexFree( index );
}

/* the normalized estimation error squared (NEES) averaged over Monte Carlo runs is the dimension of
 * the state if the filter is consistent with the plant. The plant is simulated by Euler-Maruyama method
 * with substeps. */
#define N_RUN 400
#define N_NEES_STEP 300
#define N_SUBSTEP 20
void assert_nees(void)
{
  dzKF kf;
  zVec x, u, y, e, pe;
  zMat pinv;
  double h, nees = 0, nis = 0, q[] = { 0.5, 2.0 }, r[] = { 0.1 };
  int run, i, j, k;
  bool result, result_nis;

  dzKFAlloc( &kf, 2, 1, 1 );
  /* a damped oscillator driven by an input */
  zMatSetElemNC( dzKFLin(&kf)->a, 0, 1, 1 );
  zMatSetElemNC( dzKFLin(&kf)->a, 1, 0,-4 );
  zMatSetElemNC( dzKFLin(&kf)->a, 1, 1,-1 );
  zMatSetElemNC( dzKFLin(&kf)->b, 1, 0, 1 );
  zMatSetElemNC( dzKFLin(&kf)->c, 0, 0, 1 );
  for( j=0; j<2; j++ ) zMatSetElemNC( dzKFProcNoiseCov(&kf), j, j, q[j] );
  zMatSetElemNC( dzKFMeasNoiseCov(&kf), 0, 0, r[0] );
  x = zVecAlloc( 2 );
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  e = zVecAlloc( 2 );
  pe = zVecAlloc( 2 );
  pinv = zMatAllocSqr( 2 );
  h = DT / N_SUBSTEP;
  for( run=0; run<N_RUN; run++ ){
    dzKFReset( &kf );
    for( j=0; j<2; j++ ) /* the initial state distributed with the initial covariance I */
      zVecSetElemNC( x, j, zRandND( NULL, 0, 1 ) );
    for( i=0; i<N_NEES_STEP; i++ ){
      zVecSetElemNC( u, 0, sin( i*DT ) );
      for( k=0; k<N_SUBSTEP; k++ ){
        double x0 = zVecElemNC(x,0), x1 = zVecElemNC(x,1);
        zVecSetElemNC( x, 0, x0 + x1*h + sqrt( q[0]*h ) * zRandND( NULL, 0, 1 ) );
        zVecSetElemNC( x, 1, x1 + ( -4*x0 - x1 + zVecElemNC(u,0) )*h + sqrt( q[1]*h ) * zRandND( NULL, 0, 1 ) );
      }
      zVecSetElemNC( y, 0, zVecElemNC(x,0) + sqrt( r[0] ) * zRandND( NULL, 0, 1 ) );
      dzKFUpdate( &kf, u, y, DT );
      nis += dzKFNIS(&kf);
      zVecSub( x, dzKFState(&kf), e );
      zMatInv( dzKFCov(&kf), pinv );
      zMulMatVec( pinv, e, pe );
      nees += zVecInnerProd( e, pe );
    }
  }
  nees /= N_RUN * N_NEES_STEP;
  result = fabs( nees - 2 ) < 0.2;
  if( !result ) eprintf( "averaged NEES = %g (expected 2)\n", nees );
  zAssert( dzKFUpdate (consistency by NEES), result );
  /* the normalized innovation squared (NIS) averaged is the measurement size if the filter is consistent. */
  nis /= N_RUN * N_NEES_STEP;
  result_nis = fabs( nis - 1 ) < 0.1;
  if( !result_nis ) eprintf( "averaged NIS = %g (expected 1)\n", nis );
  zAssert( dzKFUpdate (consistency by NIS), result_nis );
  dzKFDestroy( &kf );
  zVecFreeAtOnce( 5, x, u, y, e, pe );
  zMatFree( pinv );
}

/* the innovation, its covariance and the normalized innovation squared are those before the correction. */
void assert_innov(void)
{
  dzKF kf;
  zVec u, y, e, se;
  zMat s, sinv;
  double nis;
  int k;
  bool result = true;

  dzKFAlloc( &kf, 3, 2, 2 );
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  e = zVecAlloc( 2 );
  se = zVecAlloc( 2 );
  s = zMatAllocSqr( 2 );
  sinv = zMatAllocSqr( 2 );
  for( k=0; k<100; k++ ){
    zMatRandUniform( dzKFLin(&kf)->c, -1, 1 );
    zMatRandUniform( dzKFLin(&kf)->d, -1, 1 );
    rand_psd( dzKFCov(&kf), -1, 1 );
    rand_psd( dzKFMeasNoiseCov(&kf), -1, 1 );
    zVecRandUniform( dzKFState(&kf), -1, 1 );
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    /* e = y - C x - D u, S = C P C^T + R, NIS = e^T S^-1 e */
    zMulMatVec( dzKFLin(&kf)->c, dzKFState(&kf), e );
    zVecSubDRC( e, y );
    zVecRevDRC( e );
    zMulMatVec( dzKFLin(&kf)->d, u, se );
    zVecSubDRC( e, se );
    zMulMatMatT( dzKFCov(&kf), dzKFLin(&kf)->c, kf.data._ph );
    zMulMatMat( dzKFLin(&kf)->c, kf.data._ph, s );
    zMatAddDRC( s, dzKFMeasNoiseCov(&kf) );
    zMatInv( s, sinv );
    zMulMatVec( sinv, e, se );
    nis = zVecInnerProd( e, se );
    if( !dzKFCorrect( &kf, u, y ) ||
        !zVecEqual( dzKFInnov(&kf), e, 1.0e-12 ) ||
        !zMatEqual( dzKFInnovCov(&kf), s, 1.0e-12 ) ||
        !zIsTol( dzKFNIS(&kf) - nis, 1.0e-10 * ( 1 + nis ) ) ){
      eprintf( "NIS = %.15g, expected %.15g\n", dzKFNIS(&kf), nis );
      result = false;
    }
  }
  zAssert( dzKFCorrect (innovation and normalized innovation squared), result );
  dzKFDestroy( &kf );
  zVecFreeAtOnce( 4, u, y, e, se );
  zMatFreeAtOnce( 2, s, sinv );
}

/* a measurement of which the normalized innovation squared exceeds the gate is rejected. */
void assert_gate(void)
{
  dzKF kf;
  zVec u, y, x;
  zMat p, k;
  bool result_accept, result_reject, result_update;

  create_scalar_kf( &kf, -1, 1, 1 ); /* S = P + R = 2 */
  dzKFGate(&kf) = 6.63; /* 99% point of the chi-square distribution of one degree of freedom */
  u = zVecAlloc( 1 );
  y = zVecCreateList( 1, 2.0 ); /* NIS = 2^2 / 2 = 2 */
  result_accept = dzKFCorrect( &kf, u, y ) && zIsTol( dzKFNIS(&kf) - 2, zTOL ) && !zVecIsTiny( dzKFState(&kf) );
  x = zVecClone( dzKFState(&kf) );
  p = zMatClone( dzKFCov(&kf) );
  k = zMatClone( dzKFGain(&kf) );
  zVecSetElemNC( y, 0, zVecElemNC(x,0) + 10 ); /* NIS = 10^2 / S > 6.63 */
  result_reject = !dzKFCorrect( &kf, u, y ) && dzKFNIS(&kf) > 6.63 &&
    zIsTol( zVecElemNC(dzKFInnov(&kf),0) - 10, zTOL ) &&
    zVecEqual( dzKFState(&kf), x, 0 ) && zMatEqual( dzKFCov(&kf), p, 0 ) && zMatEqual( dzKFGain(&kf), k, 0 );
  /* the estimate is predicted, while the correction is skipped */
  result_update = !dzKFUpdate( &kf, u, y, DT ) && !zVecEqual( dzKFState(&kf), x, 0 );
  zAssert( dzKFCorrect (gate of the normalized innovation squared), result_accept && result_reject && result_update );
  dzKFDestroy( &kf );
  zVecFreeAtOnce( 3, u, y, x );
  zMatFreeAtOnce( 2, p, k );
}

/* a correction with a part of the measurement selected by the mask is compared with that of a filter of
 * which the measurement consists only of the selected components. */
#define N_MASK_STEP 300
void assert_mask(void)
{
  dzKF kf, kfs[8];
  zVec u, y, ys;
  int sel[3], i, j, k, l, m, pattern;
  bool result = true, ret;

  dzKFAlloc( &kf, 3, 2, 3 );
  zMatRandUniform( dzKFLin(&kf)->a, -3, 3 );
  for( i=0; i<3; i++ ) zMatElemNC(dzKFLin(&kf)->a,i,i) -= 3;
  zMatRandUniform( dzKFLin(&kf)->b, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->c, -1, 1 );
  zMatRandUniform( dzKFLin(&kf)->d, -1, 1 );
  rand_psd( dzKFProcNoiseCov(&kf), -1, 1 );
  rand_psd( dzKFMeasNoiseCov(&kf), -1, 1 ); /* not diagonal */
  for( i=0; i<3; i++ ) zMatElemNC(dzKFMeasNoiseCov(&kf),i,i) += 0.1;
  /* filters of the measurement of the components selected by the patterns 1, ..., 7 */
  for( pattern=1; pattern<8; pattern++ ){
    for( m=0, j=0; j<3; j++ ) if( pattern & ( 1 << j ) ) sel[m++] = j;
    dzKFAlloc( &kfs[pattern], 3, 2, m );
    zMatCopy( dzKFLin(&kf)->a, dzKFLin(&kfs[pattern])->a );
    zMatCopy( dzKFLin(&kf)->b, dzKFLin(&kfs[pattern])->b );
    for( k=0; k<m; k++ ){
      for( l=0; l<3; l++ ) zMatSetElemNC( dzKFLin(&kfs[pattern])->c, k, l, zMatElemNC(dzKFLin(&kf)->c,sel[k],l) );
      for( l=0; l<2; l++ ) zMatSetElemNC( dzKFLin(&kfs[pattern])->d, k, l, zMatElemNC(dzKFLin(&kf)->d,sel[k],l) );
      for( l=0; l<m; l++ ) zMatSetElemNC( dzKFMeasNoiseCov(&kfs[pattern]), k, l, zMatElemNC(dzKFMeasNoiseCov(&kf),sel[k],sel[l]) );
    }
  }
  u = zVecAlloc( 2 );
  y = zVecAlloc( 3 );
  for( i=0; i<N_MASK_STEP; i++ ){
    zVecRandUniform( u, -1, 1 );
    zVecRandUniform( y, -1, 1 );
    dzKFPredict( &kf, u, DT );
    pattern = zRandI( 0, 7 );
    for( j=0; j<3; j++ ){
      if( pattern & ( 1 << j ) )
        dzKFMeasEnable( &kf, j );
      else
        dzKFMeasDisable( &kf, j );
      if( dzKFMeasIsEnabled( &kf, j ) != ( ( pattern & ( 1 << j ) ) != 0 ) ) result = false;
    }
    if( pattern == 0 ){ /* no measurement */
      zVecCopy( dzKFState(&kf), dzKFState(&kfs[7]) );
      zMatCopy( dzKFCov(&kf), dzKFCov(&kfs[7]) );
      if( !dzKFCorrect( &kf, u, y ) || dzKFNIS(&kf) != 0 ||
          !zVecEqual( dzKFState(&kf), dzKFState(&kfs[7]), 0 ) || !zMatEqual( dzKFCov(&kf), dzKFCov(&kfs[7]), 0 ) )
        result = false;
      continue;
    }
    for( m=0, j=0; j<3; j++ ) if( pattern & ( 1 << j ) ) sel[m++] = j;
    ys = zVecAlloc( m );
    for( k=0; k<m; k++ ) zVecSetElemNC( ys, k, zVecElemNC(y,sel[k]) );
    zVecCopy( dzKFState(&kf), dzKFState(&kfs[pattern]) );
    zMatCopy( dzKFCov(&kf), dzKFCov(&kfs[pattern]) );
    ret = dzKFCorrect( &kf, u, y );
    if( !ret || !dzKFCorrect( &kfs[pattern], u, ys ) ||
        zVecSizeNC(dzKFInnov(&kf)) != m || zMatRowSizeNC(dzKFInnovCov(&kf)) != m || zMatColSizeNC(dzKFGain(&kf)) != m ||
        !zVecEqual( dzKFState(&kf), dzKFState(&kfs[pattern]), 1.0e-12 ) ||
        !zMatEqual( dzKFCov(&kf), dzKFCov(&kfs[pattern]), 1.0e-12 ) ||
        !zVecEqual( dzKFInnov(&kf), dzKFInnov(&kfs[pattern]), 1.0e-12 ) ||
        !zMatEqual( dzKFInnovCov(&kf), dzKFInnovCov(&kfs[pattern]), 1.0e-12 ) ||
        !zMatEqual( dzKFGain(&kf), dzKFGain(&kfs[pattern]), 1.0e-12 ) ||
        !zIsTol( dzKFNIS(&kf) - dzKFNIS(&kfs[pattern]), 1.0e-10 * ( 1 + dzKFNIS(&kf) ) ) ){
      eprintf( "step %d, pattern %d: mismatch\n", i, pattern );
      result = false;
    }
    zVecFree( ys );
  }
  zAssert( dzKFCorrect (measurement mask), result );
  dzKFDestroy( &kf );
  for( pattern=1; pattern<8; pattern++ ) dzKFDestroy( &kfs[pattern] );
  zVecFree( u );
  zVecFree( y );
}

void assert_correct_fail(void)
{
  dzKF kf;
  zVec u, y, x;
  bool result;

  create_scalar_kf( &kf, -1, 0, 0 );
  zMatZero( dzKFInitCov(&kf) );
  dzKFReset( &kf );
  zVecSetElemNC( dzKFState(&kf), 0, 1.0 );
  u = zVecAlloc( 1 );
  y = zVecCreateList( 1, 5.0 );
  x = zVecClone( dzKFState(&kf) );
  eprintf( "(an error message about the covariance of the innovation is expected to follow.)\n" );
  result = !dzKFCorrect( &kf, u, y ) && zVecEqual( dzKFState(&kf), x, zTOL ) && zMatIsTiny( dzKFCov(&kf) ) &&
    dzKFNIS(&kf) == -1;
  zAssert( dzKFCorrect (singular covariance of the innovation), result );
  dzKFDestroy( &kf );
  zVecFreeAtOnce( 3, u, y, x );
}

bool kf_is_cleared(dzKF *kf)
{
  return !dzKFLin(kf)->a && !dzKFLin(kf)->d && !dzKFState(kf) && !dzKFCov(kf) && !dzKFMeasMask(kf) && !kf->_xp ? true : false;
}

void assert_alloc(void)
{
  dzKF kf;
  zMat ident;
  bool result_default, result_invalid;

  ident = zMatAllocSqr( 3 );
  zMatIdent( ident );
  result_default = dzKFAlloc( &kf, 3, 2, 2 ) &&
    zVecIsTiny( dzKFState(&kf) ) && zMatEqual( dzKFCov(&kf), ident, 0 ) &&
    zMatEqual( dzKFInitCov(&kf), ident, 0 ) &&
    zMatIsTiny( dzKFProcNoiseCov(&kf) ) &&
    zMatRowSizeNC(dzKFMeasNoiseCov(&kf)) == 2 && zMatElemNC(dzKFMeasNoiseCov(&kf),0,0) == 1 &&
    zMatElemNC(dzKFMeasNoiseCov(&kf),1,1) == 1 && zMatElemNC(dzKFMeasNoiseCov(&kf),0,1) == 0 &&
    dzKFMeasIsEnabled( &kf, 0 ) && dzKFMeasIsEnabled( &kf, 1 ) && zIsInf( dzKFGate(&kf) ) == 1 &&
    dzKFDim(&kf) == 3 && dzKFInputSize(&kf) == 2 && dzKFMeasSize(&kf) == 2;
  dzKFDestroy( &kf );
  result_default = result_default && kf_is_cleared( &kf );
  zMatFree( ident );
  eprintf( "(error messages about invalid sizes are expected to follow.)\n" );
  result_invalid = !dzKFAlloc( &kf, 0, 1, 1 ) && kf_is_cleared( &kf ) &&
                   !dzKFAlloc( &kf, 2, 0, 1 ) && kf_is_cleared( &kf ) &&
                   !dzKFAlloc( &kf, 2, 1, 0 ) && kf_is_cleared( &kf );
  zAssert( dzKFAlloc + dzKFDestroy (default values), result_default );
  zAssert( dzKFAlloc (invalid sizes), result_invalid );
}

/* systems */

#define KF_VALID "name: kf\ntype: KF\na: ( 2, 2 ) { 0, 1, -4, -1 }\nb: ( 2, 1 ) { 0, 1 }\nc: ( 1, 2 ) { 1, 0 }\nq: ( 2, 2 ) { 0.5, 0, 0, 2 }\nr: ( 1, 1 ) { 0.1 }\n"

bool write_ztk(const char *str)
{
  FILE *fp;

  if( !( fp = fopen( ZTKFILE, "w" ) ) ) return false;
  fprintf( fp, "[dzco::sys]\n%s", str );
  fclose( fp );
  return true;
}

bool read_sys(dzSys *sys, const char *str)
{
  ZTK ztk;
  bool ret = false;

  if( !write_ztk( str ) ) return false;
  ZTKInit( &ztk );
  if( ZTKParse( &ztk, ZTKFILE ) && ZTKTagRewind( &ztk ) )
    ret = dzSysFromZTK( sys, &ztk ) ? true : false;
  ZTKDestroy( &ztk );
  return ret;
}

bool sys_is_cleared(dzSys *sys)
{
  return !zNamePtr(sys) && dzSysInputNum(sys) == 0 && !dzSysOutput(sys) && !sys->prp && !sys->com ? true : false;
}

bool check_sys_fail(const char *str)
{
  dzSys sys;
  return !read_sys( &sys, str ) && sys_is_cleared( &sys );
}

void assert_ztk(void)
{
  dzSys sys;
  dzSysArray arr, arr2;
  dzKF *kf;
  bool result_read, result_default, result_write = false, result_fail;

  result_read = read_sys( &sys, KF_VALID ) && ( kf = dzSysKF(&sys) ) &&
    dzSysInputNum(&sys) == 2 && dzSysOutputNum(&sys) == 2 &&
    zMatElemNC(dzKFProcNoiseCov(kf),1,1) == 2.0 && zMatElemNC(dzKFMeasNoiseCov(kf),0,0) == 0.1 &&
    zMatElemNC(dzKFInitCov(kf),0,0) == 1.0 && zMatElemNC(dzKFInitCov(kf),0,1) == 0.0;
  dzSysDestroy( &sys );
  result_default = read_sys( &sys, "name: kf\ntype: KF\na: ( 1, 1 ) { -1 }\nb: ( 1, 1 ) { 1 }\nc: ( 1, 1 ) { 1 }\n" ) &&
    zMatIsTiny( dzKFProcNoiseCov(dzSysKF(&sys)) ) && zMatElemNC(dzKFMeasNoiseCov(dzSysKF(&sys)),0,0) == 1.0;
  dzSysDestroy( &sys );
  /* write and read */
  write_ztk( KF_VALID );
  if( dzSysArrayReadZTK( &arr, ZTKFILE ) ){
    if( dzSysArrayWriteZTK( &arr, ZTKFILE ) && dzSysArrayReadZTK( &arr2, ZTKFILE ) ){
      result_write = zArraySize(&arr2) == 1 &&
        dzLinEqual( dzKFLin(dzSysKF(zArrayElemNC(&arr,0))), dzKFLin(dzSysKF(zArrayElemNC(&arr2,0))) ) &&
        zMatEqual( dzKFProcNoiseCov(dzSysKF(zArrayElemNC(&arr,0))), dzKFProcNoiseCov(dzSysKF(zArrayElemNC(&arr2,0))), zTOL ) &&
        zMatEqual( dzKFMeasNoiseCov(dzSysKF(zArrayElemNC(&arr,0))), dzKFMeasNoiseCov(dzSysKF(zArrayElemNC(&arr2,0))), zTOL );
      dzSysArrayDestroy( &arr2 );
    }
    dzSysArrayDestroy( &arr );
  }
  eprintf( "(error messages about invalid Kalman filters are expected to follow.)\n" );
  result_fail =
    check_sys_fail( "name: kf\ntype: KF\nd: ( 1, 1 ) { 1 }\n" ) && /* zero-dimensional */
    check_sys_fail( "name: kf\ntype: KF\na: ( 1, 1 ) { -1 }\nb: ( 1, 1 ) { 1 }\nc: ( 1, 1 ) { 1 }\nq: ( 2, 2 ) { 1, 0, 0, 1 }\n" ) && /* size mismatch of q */
    check_sys_fail( "name: kf\ntype: KF\na: ( 1, 1 ) { -1 }\nb: ( 1, 1 ) { 1 }\nc: ( 1, 1 ) { 1 }\nr: ( 1, 2 ) { 1, 0 }\n" ) && /* size mismatch of r */
    check_sys_fail( "name: kf\ntype: KF\na: ( 1, 1 ) { -1 }\n" ); /* b and c lacking */
  remove( ZTKFILE );
  zAssert( dzSysFromZTK (Kalman filter), result_read );
  zAssert( dzSysFromZTK (Kalman filter with the default covariances), result_default );
  zAssert( dzSysArrayWriteZTK + dzSysArrayReadZTK (Kalman filter), result_write );
  zAssert( dzSysFromZTK (invalid Kalman filters), result_fail );
}

/* a Kalman filter as a system is compared with that updated directly. */
void assert_sys_update(void)
{
  dzSys sys;
  dzKF kf;
  double in[3]; /* two inputs and one measurement */
  zVec u, y;
  int i, j;
  bool result = true, result_refresh;

  dzSysKFAlloc( &sys, 2, 2, 1 );
  dzKFAlloc( &kf, 2, 2, 1 );
  zMatRandUniform( dzKFLin(dzSysKF(&sys))->a, -3, 3 );
  zMatRandUniform( dzKFLin(dzSysKF(&sys))->b, -1, 1 );
  zMatRandUniform( dzKFLin(dzSysKF(&sys))->c, -1, 1 );
  zMatSetElemNC( dzKFProcNoiseCov(dzSysKF(&sys)), 0, 0, 1.0 );
  zMatCopy( dzKFLin(dzSysKF(&sys))->a, dzKFLin(&kf)->a );
  zMatCopy( dzKFLin(dzSysKF(&sys))->b, dzKFLin(&kf)->b );
  zMatCopy( dzKFLin(dzSysKF(&sys))->c, dzKFLin(&kf)->c );
  zMatCopy( dzKFProcNoiseCov(dzSysKF(&sys)), dzKFProcNoiseCov(&kf) );
  for( j=0; j<3; j++ ) dzSysInputPtr(&sys,j) = &in[j];
  u = zVecAlloc( 2 );
  y = zVecAlloc( 1 );
  for( i=0; i<N_STEP; i++ ){
    for( j=0; j<3; j++ ) in[j] = zRandF( -1, 1 );
    zVecSetElemList( u, in[0], in[1] );
    zVecSetElemList( y, in[2] );
    dzKFUpdate( &kf, u, y, DT );
    if( !zVecEqual( dzSysUpdate( &sys, DT ), dzKFState(&kf), 0 ) ) result = false;
  }
  dzSysRefresh( &sys );
  result_refresh = zVecIsTiny( dzSysOutput(&sys) ) && zVecIsTiny( dzKFState(dzSysKF(&sys)) ) &&
                   zMatEqual( dzKFCov(dzSysKF(&sys)), dzKFInitCov(dzSysKF(&sys)), 0 );
  zAssert( dzSysKFAlloc + dzSysUpdate, result );
  zAssert( dzSysRefresh (Kalman filter), result_refresh );
  dzSysDestroy( &sys );
  dzKFDestroy( &kf );
  zVecFree( u );
  zVecFree( y );
}

int main(void)
{
  zRandInit();
  assert_scalar_steady();
  assert_mimo_decoupled();
  assert_cov_property();
  assert_nees();
  assert_innov();
  assert_gate();
  assert_mask();
  assert_correct_fail();
  assert_alloc();
  assert_ztk();
  assert_sys_update();
  return EXIT_SUCCESS;
}
