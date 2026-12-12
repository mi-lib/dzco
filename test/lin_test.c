#include <dzco/dz_sys.h>

void linsys_xfer(dzLin *lin, zMat a, zVec b, zVec c, zMat t)
{
  zMat at;

  at = zMatAllocSqr( dzLinDim(lin) );
  zMulMatMat( a, t, at );
  zMulInvMatMat( t, at, lin->a );
  zLESolveGauss( t, b, lin->b );
  zMulMatTVec( t, c, lin->c );
  zMatFree( at );
}

/* a diagonal system which is controllable and observable with a margin, and a well-conditioned
 * transformation matrix, since nearly uncontrollable or unobservable systems cannot be distinguished
 * numerically: the eigenvalues are separated by at least 2, and the components of b and c are at least 1
 * in magnitude. */
void random_modal_sys(zMat a, zVec b, zVec c, zMat t)
{
  int i;

  zMatZero( a );
  for( i=0; i<zMatRowSizeNC(a); i++ ){
    zMatSetElemNC( a, i, i, -10 + 4*i + zRandF(0,2) );
    zVecSetElemNC( b, i, zRandF(1,10) * ( zRandI(0,1) ? 1 : -1 ) );
    zVecSetElemNC( c, i, zRandF(1,10) * ( zRandI(0,1) ? 1 : -1 ) );
  }
  zMatRandUniform( t, -0.3, 0.3 );
  for( i=0; i<zMatRowSizeNC(t); i++ ) zMatElemNC(t,i,i) += 1.0;
}

void assert_lin_co(void)
{
  const int dim = 5;
  dzLin lin;
  zMat a, t;
  zVec b, c;
  double tmp;
  bool result_ctl, result_obs;

  dzLinAlloc( &lin, dim );
  a = zMatAllocSqr( dim );
  b = zVecAlloc( dim );
  c = zVecAlloc( dim );
  t = zMatAllocSqr( dim );
  random_modal_sys( a, b, c, t );
  lin.d = 0;

  result_ctl = result_obs = true;
  linsys_xfer( &lin, a, b, c, t );
  if( !dzLinIsCtrl( &lin ) ) result_ctl = false;
  if( !dzLinIsObs( &lin ) ) result_obs = false;
  tmp = zVecElemNC(b,1); zVecElemNC(b,1) = 0;
  linsys_xfer( &lin, a, b, c, t );
  if( dzLinIsCtrl( &lin ) ) result_ctl = false;
  if( !dzLinIsObs( &lin ) ) result_obs = false;
  zVecElemNC(b,1) = tmp;
  zVecElemNC(c,1) = 0;
  linsys_xfer( &lin, a, b, c, t );
  if( !dzLinIsCtrl( &lin ) ) result_ctl = false;
  if( dzLinIsObs( &lin ) ) result_obs = false;
  zVecElemNC(b,1) = 0;
  linsys_xfer( &lin, a, b, c, t );
  if( dzLinIsCtrl( &lin ) ) result_ctl = false;
  if( dzLinIsObs( &lin ) ) result_obs = false;
  zAssert( dzLinIsCtrl, result_ctl );
  zAssert( dzLinIsObs, result_obs );

  dzLinDestroy( &lin );
  zMatFree( a );
  zVecFree( b );
  zVecFree( c );
  zMatFree( t );
}

void assert_tf_lin_canon(void)
{
  dzTF tf;
  dzLin lin, lin_ans;
  bool result;

  /* case 1 */
  dzTFAlloc( &tf, 0, 2 );
  dzTFSetNumList( &tf, 2.0 );
  dzTFSetDenList( &tf, 5.0, 6.0, 1.0 );

  dzTF2LinCtrlCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0, 1.0, -5.0,-6.0 );
  lin_ans.b = zVecCreateList( 2, 0.0, 1.0 );
  lin_ans.c = zVecCreateList( 2, 2.0, 0.0 );
  lin_ans.d = 0;
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinCtrlCanon (case1), result );

  dzTF2LinObsCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0,-5.0, 1.0,-6.0 );
  lin_ans.b = zVecCreateList( 2, 2.0, 0.0 );
  lin_ans.c = zVecCreateList( 2, 0.0, 1.0 );
  lin_ans.d = 0;
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinObsCanon (case1), result );

  dzTFDestroy( &tf );

  /* case 2 */
  dzTFAlloc( &tf, 2, 2 );
  dzTFSetNumList( &tf, 9.0, 7.0, 1.0 );
  dzTFSetDenList( &tf, 5.0, 6.0, 1.0 );

  dzTF2LinCtrlCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0, 1.0, -5.0,-6.0 );
  lin_ans.b = zVecCreateList( 2, 0.0, 1.0 );
  lin_ans.c = zVecCreateList( 2, 4.0, 1.0 );
  lin_ans.d = 1;
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinCtrlCanon (case2), result );

  dzTF2LinObsCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0,-5.0, 1.0,-6.0 );
  lin_ans.b = zVecCreateList( 2, 4.0, 1.0 );
  lin_ans.c = zVecCreateList( 2, 0.0, 1.0 );
  lin_ans.d = 1.0;
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinObsCanon (case2), result );
  dzTFDestroy( &tf );
}

#define N 100

void assert_lqr(void)
{
  dzSys sys;
  dzLin *lin;
  double input;
  zVec q, opt_gain;
  double q2, r;
  int i;
  bool result = true;

  zRandInit();
  /* create a linear system */
  dzSysLinAlloc( &sys, 2 );
  lin = dzSysLin(&sys);
  zMatSetElem( lin->a, 0, 1, 1 ); /* transition matrix */
  zVecSetElem( lin->b, 1, 1 ); /* input coefficient vector */
  zVecSetElem( lin->c, 0, 1 ); /* output coefficient vector */
  lin->d = 0; /* output transfer coefficient */
  dzSysInputPtr(&sys,0) = &input;
  q = zVecAlloc( 2 );
  opt_gain = zVecAlloc( 2 );

  for( i=0; i<N; i++ ){
    q2 = zRandF( zTOL, 10 );
    r = zRandF( zTOL, 10 );
    zVecSetElemList( q, 1.0, q2 );
    if( !dzLinLQR( dzSysLin(&sys), q, r, opt_gain ) ) exit( 1 );
    /* compare with analytical solution */
    if( !zIsTiny( zVecElemNC(opt_gain,0) - 1.0/sqrt(r) ) ||
        !zIsTiny( zVecElemNC(opt_gain,1) - sqrt(2*sqrt(r)+q2)/sqrt(r) ) ){
      result = false;
      break;
    }
  }
  zAssert( dzLinLQR, result );

  zVecFree( q );
  zVecFree( opt_gain );
  dzSysDestroy( &sys );
}

void assert_state_feedback_is_stable(void)
{
  dzLin lin;
  zMat a, t;
  zVec c, q, f, f_err;
  double k1, k2, r;
  int i;
  bool result_2nd = true, result_lqr = true, result_unstabilizable, result_size;

  /* double integrator: the closed-loop characteristic polynomial is s^2 + k2 s + k1 */
  dzLinAlloc( &lin, 2 );
  zMatSetElem( lin.a, 0, 1, 1 );
  zVecSetElem( lin.b, 1, 1 );
  f = zVecAlloc( 2 );
  f_err = zVecAlloc( 3 );
  for( i=0; i<N; i++ ){
    k1 = zRandF( -10, 10 );
    k2 = zRandF( -10, 10 );
    zVecSetElemList( f, k1, k2 );
    if( dzLinStateFeedbackIsStable( &lin, f ) != ( k1 > 0 && k2 > 0 ) ){
      result_2nd = false;
      break;
    }
  }
  result_size = !dzLinStateFeedbackIsStable( &lin, f_err );
  /* an unstable mode uncontrollable by the input */
  zMatZero( lin.a );
  zMatSetElem( lin.a, 0, 0, 1 );
  zMatSetElem( lin.a, 1, 1, 2 );
  zVecSetElemList( lin.b, 1.0, 0.0 );
  result_unstabilizable = true;
  for( i=0; i<N; i++ ){
    zVecSetElemList( f, zRandF( -10, 10 ), zRandF( -10, 10 ) );
    if( dzLinStateFeedbackIsStable( &lin, f ) ){
      result_unstabilizable = false;
      break;
    }
  }
  dzLinDestroy( &lin );
  zVecFree( f );
  zVecFree( f_err );
  /* gains of linear quadratic optimal regulators of random controllable systems with an unstable mode */
  dzLinAlloc( &lin, 4 );
  a = zMatAllocSqr( 4 );
  t = zMatAllocSqr( 4 );
  c = zVecAlloc( 4 );
  q = zVecAlloc( 4 );
  f = zVecAlloc( 4 );
  for( i=0; i<N; i++ ){
    random_modal_sys( a, f, c, t );
    linsys_xfer( &lin, a, f, c, t );
    zVecRandUniform( q, zTOL, 10 );
    r = zRandF( zTOL, 10 );
    if( !dzLinLQR( &lin, q, r, f ) || !dzLinStateFeedbackIsStable( &lin, f ) ){
      result_lqr = false;
      break;
    }
  }
  dzLinDestroy( &lin );
  zMatFree( a );
  zMatFree( t );
  zVecFree( c );
  zVecFree( q );
  zVecFree( f );
  zAssert( dzLinStateFeedbackIsStable (double integrator), result_2nd );
  zAssert( dzLinStateFeedbackIsStable (unstabilizable system), result_unstabilizable );
  zAssert( dzLinStateFeedbackIsStable (size mismatch), result_size );
  zAssert( dzLinStateFeedbackIsStable (LQR of random systems), result_lqr );
}

int main(void)
{
  zRandInit();
  assert_lin_co();
  assert_tf_lin_canon();
  assert_lqr();
  assert_state_feedback_is_stable();
  return EXIT_SUCCESS;
}
