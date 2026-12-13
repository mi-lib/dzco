#include <dzco/dz_sys.h>

/* transform a system (A, B, C) by x = T z to (T^-1 A T, T^-1 B, C T). */
void linsys_xfer(dzLin *lin, zMat a, zMat b, zMat c, zMat t)
{
  zMat at;

  at = zMatAllocSqr( dzLinDim(lin) );
  zMulMatMat( a, t, at );
  zMulInvMatMat( t, at, lin->a );
  zMulInvMatMat( t, b, lin->b );
  zMulMatMat( c, t, lin->c );
  zMatFree( at );
}

/* a diagonal system which is controllable and observable with a margin, and a well-conditioned
 * transformation matrix, since nearly uncontrollable or unobservable systems cannot be distinguished
 * numerically: the eigenvalues are separated by at least 2, and the components of B and C are at least 1
 * in magnitude. */
void random_modal_sys(zMat a, zMat b, zMat c, zMat t)
{
  int i, j;

  zMatZero( a );
  for( i=0; i<zMatRowSizeNC(a); i++ )
    zMatSetElemNC( a, i, i, -10 + 4*i + zRandF(0,2) );
  for( i=0; i<zMatRowSizeNC(b); i++ )
    for( j=0; j<zMatColSizeNC(b); j++ )
      zMatSetElemNC( b, i, j, zRandF(1,10) * ( zRandI(0,1) ? 1 : -1 ) );
  for( i=0; i<zMatRowSizeNC(c); i++ )
    for( j=0; j<zMatColSizeNC(c); j++ )
      zMatSetElemNC( c, i, j, zRandF(1,10) * ( zRandI(0,1) ? 1 : -1 ) );
  zMatRandUniform( t, -0.3, 0.3 );
  for( i=0; i<zMatRowSizeNC(t); i++ ) zMatElemNC(t,i,i) += 1.0;
}

/* make a mode of a diagonal system uncontrollable or unobservable. */
void zero_mode_input(zMat b, int mode)
{
  int j;
  for( j=0; j<zMatColSizeNC(b); j++ ) zMatSetElemNC( b, mode, j, 0 );
}
void zero_mode_output(zMat c, int mode)
{
  int i;
  for( i=0; i<zMatRowSizeNC(c); i++ ) zMatSetElemNC( c, i, mode, 0 );
}

bool check_lin_co(int dim, int insize, int outsize)
{
  dzLin lin;
  zMat a, b, c, t, b_org, c_org;
  bool result = false;

  dzLinAlloc( &lin, dim, insize, outsize );
  a = zMatAllocSqr( dim );
  b = zMatAlloc( dim, insize );
  c = zMatAlloc( outsize, dim );
  t = zMatAllocSqr( dim );
  random_modal_sys( a, b, c, t );
  b_org = zMatClone( b );
  c_org = zMatClone( c );

  linsys_xfer( &lin, a, b, c, t );
  if( !dzLinIsCtrl( &lin ) || !dzLinIsObs( &lin ) ) goto TERMINATE;
  zero_mode_input( b, 1 );
  linsys_xfer( &lin, a, b, c, t );
  if( dzLinIsCtrl( &lin ) || !dzLinIsObs( &lin ) ) goto TERMINATE;
  zMatCopy( b_org, b );
  zero_mode_output( c, 1 );
  linsys_xfer( &lin, a, b, c, t );
  if( !dzLinIsCtrl( &lin ) || dzLinIsObs( &lin ) ) goto TERMINATE;
  zero_mode_input( b, 1 );
  linsys_xfer( &lin, a, b, c, t );
  if( dzLinIsCtrl( &lin ) || dzLinIsObs( &lin ) ) goto TERMINATE;
  /* a mode uncontrollable by one input is still controllable by the other */
  if( insize > 1 ){
    zMatCopy( b_org, b );
    zMatCopy( c_org, c );
    zMatSetElemNC( b, 1, 0, 0 );
    linsys_xfer( &lin, a, b, c, t );
    if( !dzLinIsCtrl( &lin ) ) goto TERMINATE;
  }
  result = true;
 TERMINATE:
  dzLinDestroy( &lin );
  zMatFreeAtOnce( 6, a, b, c, t, b_org, c_org );
  return result;
}

void assert_lin_co(void)
{
  zAssert( dzLinIsCtrl + dzLinIsObs (single-input single-output), check_lin_co( 5, 1, 1 ) );
  zAssert( dzLinIsCtrl + dzLinIsObs (multiple-input multiple-output), check_lin_co( 5, 2, 3 ) );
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
  lin_ans.b = zMatCreateList( 2, 1, 0.0, 1.0 );
  lin_ans.c = zMatCreateList( 1, 2, 2.0, 0.0 );
  lin_ans.d = zMatCreateList( 1, 1, 0.0 );
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinCtrlCanon (case1), result );

  dzTF2LinObsCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0,-5.0, 1.0,-6.0 );
  lin_ans.b = zMatCreateList( 2, 1, 2.0, 0.0 );
  lin_ans.c = zMatCreateList( 1, 2, 0.0, 1.0 );
  lin_ans.d = zMatCreateList( 1, 1, 0.0 );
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
  lin_ans.b = zMatCreateList( 2, 1, 0.0, 1.0 );
  lin_ans.c = zMatCreateList( 1, 2, 4.0, 1.0 );
  lin_ans.d = zMatCreateList( 1, 1, 1.0 );
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinCtrlCanon (case2), result );

  dzTF2LinObsCanon( &tf, &lin );
  dzLinInit( &lin_ans );
  lin_ans.a = zMatCreateList( 2, 2, 0.0,-5.0, 1.0,-6.0 );
  lin_ans.b = zMatCreateList( 2, 1, 4.0, 1.0 );
  lin_ans.c = zMatCreateList( 1, 2, 0.0, 1.0 );
  lin_ans.d = zMatCreateList( 1, 1, 1.0 );
  result = dzLinEqual( &lin, &lin_ans );
  dzLinDestroy( &lin );
  dzLinDestroy( &lin_ans );
  zAssert( dzTF2LinObsCanon (case2), result );
  dzTFDestroy( &tf );
}

#define N 100

/* a system decoupled into two SISO subsystems is compared with them. */
void assert_mimo_decoupled(void)
{
  dzLin mimo, siso[2];
  zVec u, y, us, ys;
  int i, k;
  bool result = true;

  dzLinAlloc( &mimo, 4, 2, 2 );
  for( k=0; k<2; k++ ){
    dzLinAlloc( &siso[k], 2, 1, 1 );
    zMatSetElemNC( siso[k].a, 0, 1, 1 );
    zMatSetElemNC( siso[k].a, 1, 0, zRandF(-10,-1) );
    zMatSetElemNC( siso[k].a, 1, 1, zRandF(-10,-1) );
    zMatSetElemNC( siso[k].b, 1, 0, zRandF(1,5) );
    zMatSetElemNC( siso[k].c, 0, 0, zRandF(1,5) );
    zMatSetElemNC( siso[k].c, 0, 1, zRandF(1,5) );
    zMatSetElemNC( siso[k].d, 0, 0, zRandF(-1,1) );
    zMatPutNC( mimo.a, 2*k, 2*k, siso[k].a );
    zMatPutNC( mimo.b, 2*k, k, siso[k].b );
    zMatPutNC( mimo.c, k, 2*k, siso[k].c );
    zMatSetElemNC( mimo.d, k, k, zMatElemNC(siso[k].d,0,0) );
  }
  zMatSetElemNC( mimo.d, 0, 1, 0.5 ); /* a cross term from the second input to the first output */
  u = zVecAlloc( 2 );
  y = zVecAlloc( 2 );
  us = zVecAlloc( 1 );
  ys = zVecAlloc( 1 );
  for( i=0; i<N; i++ ){
    zVecRandUniform( u, -1, 1 );
    dzLinStateUpdate( &mimo, u, 0.01 );
    dzLinOutput( &mimo, u, y );
    for( k=0; k<2; k++ ){
      zVecSetElemNC( us, 0, zVecElemNC(u,k) );
      dzLinStateUpdate( &siso[k], us, 0.01 );
      dzLinOutput( &siso[k], us, ys );
      if( k == 0 ) zVecElemNC(ys,0) += 0.5 * zVecElemNC(u,1);
      if( !zIsTiny( zVecElemNC(y,k) - zVecElemNC(ys,0) ) ) result = false;
    }
  }
  zAssert( dzLinStateUpdate + dzLinOutput (multiple-input multiple-output), result );
  dzLinDestroy( &mimo );
  dzLinDestroy( &siso[0] );
  dzLinDestroy( &siso[1] );
  zVecFree( u );
  zVecFree( y );
  zVecFree( us );
  zVecFree( ys );
}

/* the double integrator dx1 = x2, dx2 = u has the optimal gain (1/sqrt(r), sqrt(2sqrt(r)+q2)/sqrt(r))
 * for the weights Q = diag(1,q2) and R = r. The gain is compared with it by the relative error, since
 * the round-off error of the solution P of Riccati equation is amplified by R^-1 in the gain R^-1 B^T P,
 * which becomes large for a small r. */
bool check_lqr_double_integrator(zMat f, int row, int col, double q2, double r)
{
  double f1, f2;

  f1 = 1.0 / sqrt( r );
  f2 = sqrt( 2*sqrt(r) + q2 ) / sqrt( r );
  return zIsTol( zMatElemNC(f,row,col) - f1, zTOL * f1 ) &&
         zIsTol( zMatElemNC(f,row,col+1) - f2, zTOL * f2 ) ? true : false;
}

void assert_lqr(void)
{
  dzSys sys;
  dzLin *lin, lin2;
  double input;
  zVec q, r, q2, r2;
  zMat opt_gain, opt_gain2;
  int i, j, k;
  bool result = true, result_mimo = true;

  /* create a linear system */
  dzSysLinAlloc( &sys, 2, 1, 1 );
  lin = dzSysLin(&sys);
  zMatSetElem( lin->a, 0, 1, 1 ); /* transition matrix */
  zMatSetElem( lin->b, 1, 0, 1 ); /* input coefficient matrix */
  zMatSetElem( lin->c, 0, 0, 1 ); /* output coefficient matrix */
  dzSysInputPtr(&sys,0) = &input;
  q = zVecAlloc( 2 );
  r = zVecAlloc( 1 );
  opt_gain = zMatAlloc( 1, 2 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( q, 1.0, zRandF( zTOL, 10 ) );
    zVecSetElemList( r, zRandF( zTOL, 10 ) );
    if( !dzLinLQR( dzSysLin(&sys), q, r, opt_gain ) ||
        !check_lqr_double_integrator( opt_gain, 0, 0, zVecElemNC(q,1), zVecElemNC(r,0) ) ){
      result = false;
      break;
    }
  }
  zAssert( dzLinLQR (single-input), result );
  zVecFree( q );
  zVecFree( r );
  zMatFree( opt_gain );
  dzSysDestroy( &sys );

  /* two double integrators driven by two inputs */
  dzLinAlloc( &lin2, 4, 2, 2 );
  for( k=0; k<2; k++ ){
    zMatSetElemNC( lin2.a, 2*k, 2*k+1, 1 );
    zMatSetElemNC( lin2.b, 2*k+1, k, 1 );
    zMatSetElemNC( lin2.c, k, 2*k, 1 );
  }
  q2 = zVecAlloc( 4 );
  r2 = zVecAlloc( 2 );
  opt_gain2 = zMatAlloc( 2, 4 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( q2, 1.0, zRandF( zTOL, 10 ), 1.0, zRandF( zTOL, 10 ) );
    zVecSetElemList( r2, zRandF( zTOL, 10 ), zRandF( zTOL, 10 ) );
    if( !dzLinLQR( &lin2, q2, r2, opt_gain2 ) ){
      result_mimo = false;
      break;
    }
    for( k=0; k<2; k++ ){
      if( !check_lqr_double_integrator( opt_gain2, k, 2*k, zVecElemNC(q2,2*k+1), zVecElemNC(r2,k) ) )
        result_mimo = false;
      for( j=0; j<4; j++ ) /* no coupling relative to the gain of the corresponding input */
        if( j / 2 != k && !zIsTol( zMatElemNC(opt_gain2,k,j), zTOL * zMatElemNC(opt_gain2,k,2*k+1) ) ) result_mimo = false;
    }
    if( !result_mimo ) break;
  }
  zAssert( dzLinLQR (multiple-input), result_mimo );
  dzLinDestroy( &lin2 );
  zVecFree( q2 );
  zVecFree( r2 );
  zMatFree( opt_gain2 );
}

bool check_lqr_random(int dim, int insize)
{
  dzLin lin;
  zMat a, b, c, t, f;
  zVec q, r;
  int i;
  bool result = true;

  dzLinAlloc( &lin, dim, insize, 1 );
  a = zMatAllocSqr( dim );
  b = zMatAlloc( dim, insize );
  c = zMatAlloc( 1, dim );
  t = zMatAllocSqr( dim );
  f = zMatAlloc( insize, dim );
  q = zVecAlloc( dim );
  r = zVecAlloc( insize );
  for( i=0; i<N; i++ ){
    random_modal_sys( a, b, c, t );
    linsys_xfer( &lin, a, b, c, t );
    zVecRandUniform( q, zTOL, 10 );
    zVecRandUniform( r, zTOL, 10 );
    if( !dzLinLQR( &lin, q, r, f ) || !dzLinStateFeedbackIsStable( &lin, f ) ){
      result = false;
      break;
    }
  }
  dzLinDestroy( &lin );
  zMatFreeAtOnce( 5, a, b, c, t, f );
  zVecFree( q );
  zVecFree( r );
  return result;
}

void assert_state_feedback_is_stable(void)
{
  dzLin lin;
  zMat f, f_err;
  double k1, k2;
  int i;
  bool result_2nd = true, result_unstabilizable, result_size;

  /* double integrator: the closed-loop characteristic polynomial is s^2 + k2 s + k1 */
  dzLinAlloc( &lin, 2, 1, 1 );
  zMatSetElem( lin.a, 0, 1, 1 );
  zMatSetElem( lin.b, 1, 0, 1 );
  f = zMatAlloc( 1, 2 );
  f_err = zMatAlloc( 1, 3 );
  for( i=0; i<N; i++ ){
    k1 = zRandF( -10, 10 );
    k2 = zRandF( -10, 10 );
    zMatSetElemNC( f, 0, 0, k1 );
    zMatSetElemNC( f, 0, 1, k2 );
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
  zMatSetElem( lin.b, 0, 0, 1 );
  zMatSetElem( lin.b, 1, 0, 0 );
  result_unstabilizable = true;
  for( i=0; i<N; i++ ){
    zMatRandUniform( f, -10, 10 );
    if( dzLinStateFeedbackIsStable( &lin, f ) ){
      result_unstabilizable = false;
      break;
    }
  }
  dzLinDestroy( &lin );
  zMatFree( f );
  zMatFree( f_err );
  zAssert( dzLinStateFeedbackIsStable (double integrator), result_2nd );
  zAssert( dzLinStateFeedbackIsStable (unstabilizable system), result_unstabilizable );
  zAssert( dzLinStateFeedbackIsStable (size mismatch), result_size );
  /* gains of linear quadratic optimal regulators of random controllable systems with an unstable mode */
  zAssert( dzLinStateFeedbackIsStable (LQR of random single-input systems), check_lqr_random( 4, 1 ) );
  zAssert( dzLinStateFeedbackIsStable (LQR of random multiple-input systems), check_lqr_random( 4, 2 ) );
}

/* check if the eigenvalues of a matrix are real and equal to the given values in any order. */
bool check_eig(zMat m, zVec pole)
{
  zCVec eig;
  int i, j;
  bool found, result = true;

  eig = zCVecAlloc( zMatRowSizeNC(m) );
  if( !zMatEig( m, eig, NULL, 0 ) ) result = false;
  for( i=0; result && i<zVecSizeNC(pole); i++ ){
    for( found=false, j=0; j<zCVecSizeNC(eig); j++ )
      if( zIsTol( zCVecElemNC(eig,j)->re - zVecElemNC(pole,i), zTOL*100 ) &&
          zIsTol( zCVecElemNC(eig,j)->im, zTOL*100 ) ) found = true;
    if( !found ) result = false;
  }
  zCVecFree( eig );
  return result;
}

void assert_pole_assign(void)
{
  dzLin lin, lin_mimo;
  zMat a, b, c, t, f, k, m, t_mimo;
  zVec pole;
  bool result_assign, result_obs, result_mimo;

  dzLinAlloc( &lin, 3, 1, 1 );
  a = zMatAllocSqr( 3 );
  b = zMatAlloc( 3, 1 );
  c = zMatAlloc( 1, 3 );
  t = zMatAllocSqr( 3 );
  random_modal_sys( a, b, c, t );
  linsys_xfer( &lin, a, b, c, t );
  pole = zVecCreateList( 3, -1.0, -2.0, -3.0 );
  f = zMatAlloc( 1, 3 );
  k = zMatAlloc( 3, 1 );
  m = zMatAllocSqr( 3 );
  /* A - B F */
  result_assign = dzLinPoleAssign( &lin, pole, f ) &&
    zMulMatMat( lin.b, f, m ) && zMatSub( lin.a, m, m ) && check_eig( m, pole );
  /* A - K C */
  result_obs = dzLinCreateObs( &lin, pole, k ) &&
    zMulMatMat( k, lin.c, m ) && zMatSub( lin.a, m, m ) && check_eig( m, pole );
  zAssert( dzLinPoleAssign, result_assign );
  zAssert( dzLinCreateObs, result_obs );

  /* single-input / single-output functions reject multiple-input multiple-output systems */
  dzLinAlloc( &lin_mimo, 3, 2, 2 );
  t_mimo = zMatAllocSqr( 3 );
  eprintf( "(the following errors are expected.)\n" );
  result_mimo = !dzLinPoleAssign( &lin_mimo, pole, f ) &&
                !dzLinCreateObs( &lin_mimo, pole, k ) &&
                !dzLinCtrlCanon( &lin_mimo, t_mimo ) &&
                dzLinCtrlDet( &lin_mimo ) == 0 && dzLinObsDet( &lin_mimo ) == 0;
  zAssert( dzLinPoleAssign + dzLinCreateObs + dzLinCtrlCanon + dzLinCtrlDet + dzLinObsDet (multiple-input multiple-output), result_mimo );

  dzLinDestroy( &lin );
  dzLinDestroy( &lin_mimo );
  zMatFreeAtOnce( 8, a, b, c, t, f, k, m, t_mimo );
  zVecFree( pole );
}

void assert_alloc_iosize(void)
{
  dzLin lin;
  dzSys sys;
  bool result;

  eprintf( "(the following errors are expected.)\n" );
  result = !dzLinAlloc( &lin, 2, 0, 1 ) && !lin.d &&
           !dzLinAlloc( &lin, 2, 1, 0 ) && !lin.d &&
           !dzLinAlloc( &lin, 0,-1, 1 ) && !lin.d &&
           !dzSysLinAlloc( &sys, 2, 0, 1 ) && !sys.prp && !sys.com &&
           !dzSysLinAlloc( &sys,-1, 1, 0 ) && !sys.prp && !sys.com;
  zAssert( dzLinAlloc + dzSysLinAlloc (invalid input/output sizes), result );
}

int main(void)
{
  zRandInit();
  assert_lin_co();
  assert_tf_lin_canon();
  assert_mimo_decoupled();
  assert_lqr();
  assert_state_feedback_is_stable();
  assert_pole_assign();
  assert_alloc_iosize();
  return EXIT_SUCCESS;
}
