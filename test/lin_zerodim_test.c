#include <dzco/dz_sys.h>

/* tests of a zero-dimensional linear system y = d u, which is just a static gain. */

#define ZTKFILE "lin_zerodim_test.ztk"
#define N 10

#define D 2.0

bool lin_is_zerodim(const dzLin *lin)
{
  return dzLinDim(lin) == 0 && !lin->a && !lin->b && !lin->c && !lin->x ? true : false;
}

void assert_alloc(void)
{
  dzLin lin;
  bool result_alloc, result_negative, result_destroy;

  result_alloc = dzLinAlloc( &lin, 0 ) && lin_is_zerodim( &lin ) && lin.d == 0;
  dzLinDestroy( &lin );
  result_destroy = lin_is_zerodim( &lin );
  eprintf( "(an error message about a negative dimension is expected to follow.)\n" );
  result_negative = !dzLinAlloc( &lin, -1 ) && lin_is_zerodim( &lin );
  zAssert( dzLinAlloc (zero dimension), result_alloc );
  zAssert( dzLinDestroy (zero dimension), result_destroy );
  zAssert( dzLinAlloc (negative dimension), result_negative );
}

void assert_equal(void)
{
  dzLin lin1, lin2, lin3;
  bool result;

  dzLinAlloc( &lin1, 0 ); lin1.d = D;
  dzLinAlloc( &lin2, 0 ); lin2.d = D;
  dzLinAlloc( &lin3, 1 ); lin3.d = D;
  result = dzLinEqual( &lin1, &lin2 );
  lin2.d = -D;
  result = result && !dzLinEqual( &lin1, &lin2 ) &&
           !dzLinEqual( &lin1, &lin3 ) && !dzLinEqual( &lin3, &lin1 );
  dzLinDestroy( &lin1 );
  dzLinDestroy( &lin2 );
  dzLinDestroy( &lin3 );
  zAssert( dzLinEqual (zero dimension), result );
}

void assert_update(void)
{
  dzLin lin;
  zVec k;
  double u;
  int i;
  bool result_output = true, result_feedback = true;

  dzLinAlloc( &lin, 0 );
  lin.d = D;
  k = zVecAlloc( 1 );
  for( i=0; i<N; i++ ){
    u = zRandF(-10,10);
    dzLinStateUpdate( &lin, u, 0.01 );
    dzLinObsUpdate( &lin, k, u, zRandF(-1,1), 0.01 );
    if( !zIsTiny( dzLinOutput( &lin, u ) - D*u ) ) result_output = false;
    if( !zIsTiny( dzLinStateFeedback( &lin, NULL, NULL ) ) ) result_feedback = false;
  }
  result_output = result_output && lin_is_zerodim( &lin );
  zVecFree( k );
  dzLinDestroy( &lin );
  zAssert( dzLinStateUpdate + dzLinObsUpdate + dzLinOutput (zero dimension), result_output );
  zAssert( dzLinStateFeedback (zero dimension), result_feedback );
}

void assert_analysis(void)
{
  dzLin lin;
  zMat m;
  zVec v;
  bool result;

  dzLinAlloc( &lin, 0 );
  lin.d = D;
  m = zMatAllocSqr( 1 );
  v = zVecAlloc( 1 );
  zVecSetElemNC( v, 0, 1.0 );
  eprintf( "(error messages about a zero-dimensional system are expected to follow.)\n" );
  result = !dzLinCtrlMat( &lin, m ) && !dzLinObsMat( &lin, m ) &&
           dzLinCtrlDet( &lin ) == 0 && dzLinObsDet( &lin ) == 0 &&
           !dzLinIsCtrl( &lin ) && !dzLinIsObs( &lin ) &&
           !dzLinCtrlCanon( &lin, m ) && !dzLinPoleAssign( &lin, v, v ) && !dzLinCreateObs( &lin, v, v ) &&
           !dzLinRiccatiSolve( &lin, m, 1.0, m ) && !dzLinLQR( &lin, v, 1.0, v ) &&
           !dzLinStateFeedbackIsStable( &lin, v );
  zMatFree( m );
  zVecFree( v );
  dzLinDestroy( &lin );
  zAssert( analysis and design functions (zero dimension), result );
}

void assert_tf2lin(void)
{
  dzTF tf;
  dzLin lin;
  bool result_ctrl, result_obs, result_den;

  dzTFAlloc( &tf, 0, 0 );
  dzTFSetNumList( &tf, 3.0 );
  dzTFSetDenList( &tf, 1.5 );
  result_ctrl = dzTF2LinCtrlCanon( &tf, &lin ) && lin_is_zerodim( &lin ) && zIsTiny( lin.d - D );
  dzLinDestroy( &lin );
  result_obs = dzTF2LinObsCanon( &tf, &lin ) && lin_is_zerodim( &lin ) && zIsTiny( lin.d - D );
  dzLinDestroy( &lin );
  dzTFDestroy( &tf );
  /* zero denominator */
  dzTFAlloc( &tf, 0, 0 );
  dzTFSetNumList( &tf, 3.0 );
  dzTFSetDenList( &tf, 0.0 );
  eprintf( "(an error message about an invalid denominator is expected to follow.)\n" );
  result_den = !dzTF2LinCtrlCanon( &tf, &lin );
  dzLinDestroy( &lin );
  dzTFDestroy( &tf );
  zAssert( dzTF2LinCtrlCanon (static gain), result_ctrl );
  zAssert( dzTF2LinObsCanon (static gain), result_obs );
  zAssert( dzTF2LinCtrlCanon (zero denominator), result_den );
}

bool write_ztk(const char *body)
{
  FILE *fp;

  if( !( fp = fopen( ZTKFILE, "w" ) ) ) return false;
  fprintf( fp, "[dzco::sys]\nname: gain\ntype: lin\n%s\n", body );
  fclose( fp );
  return true;
}

bool read_lin_ztk(dzSysArray *arr)
{
  dzSysArrayReadZTK( arr, ZTKFILE );
  return zArraySize(arr) == 1;
}

/* read a linear system directly by dzLinFromZTK() */
bool read_lin_direct(dzLin *lin)
{
  ZTK ztk;
  bool ret = false;

  ZTKInit( &ztk );
  if( ZTKParse( &ztk, ZTKFILE ) && ZTKTagRewind( &ztk ) )
    ret = dzLinFromZTK( lin, &ztk ) ? true : false;
  ZTKDestroy( &ztk );
  return ret;
}

void assert_ztk(void)
{
  dzSysArray arr;
  dzLin lin;
  bool result_write, result_read, result_partial;

  /* write and read */
  zArrayAlloc( &arr, dzSys, 1 );
  dzSysLinAlloc( zArrayElemNC(&arr,0), 0 );
  dzSysLin(zArrayElemNC(&arr,0))->d = D;
  zNameSet( zArrayElemNC(&arr,0), "gain" );
  result_write = dzSysArrayWriteZTK( &arr, ZTKFILE ) ? true : false;
  dzSysArrayDestroy( &arr );
  result_write = result_write && read_lin_ztk( &arr ) &&
                 lin_is_zerodim( dzSysLin(zArrayElemNC(&arr,0)) ) &&
                 zIsTiny( dzSysLin(zArrayElemNC(&arr,0))->d - D );
  dzSysArrayDestroy( &arr );
  /* a system only with d */
  result_read = write_ztk( "d: 2.0" ) && read_lin_ztk( &arr ) &&
                lin_is_zerodim( dzSysLin(zArrayElemNC(&arr,0)) ) &&
                zIsTiny( dzSysLin(zArrayElemNC(&arr,0))->d - D );
  dzSysArrayDestroy( &arr );
  /* a system lacking some of a, b and c is not accepted */
  result_partial = write_ztk( "a: ( 1, 1 ) { -1.0 }\nd: 2.0" ) && !read_lin_direct( &lin ) &&
                   lin_is_zerodim( &lin ) && lin.d == 0;
  remove( ZTKFILE );
  zAssert( dzLinFPrintZTK + dzLinFromZTK (zero dimension), result_write );
  zAssert( dzLinFromZTK (only d), result_read );
  zAssert( dzLinFromZTK (lacking b and c), result_partial );
}

void assert_sys(void)
{
  dzSys sys;
  double u;
  int i;
  bool result;

  result = dzSysLinAlloc( &sys, 0 ) && lin_is_zerodim( dzSysLin(&sys) );
  dzSysLin(&sys)->d = D;
  dzSysInputPtr(&sys,0) = &u;
  dzSysRefresh( &sys );
  for( i=0; i<N; i++ ){
    u = zRandF(-10,10);
    if( !zIsTiny( zVecElemNC( dzSysUpdate( &sys, 0.01 ), 0 ) - D*u ) ) result = false;
  }
  dzSysRefresh( &sys );
  dzSysDestroy( &sys );
  zAssert( dzSysLinAlloc + dzSysUpdate + dzSysRefresh (zero dimension), result );
}

int main(void)
{
  zRandInit();
  assert_alloc();
  assert_equal();
  assert_update();
  assert_analysis();
  assert_tf2lin();
  assert_ztk();
  assert_sys();
  return EXIT_SUCCESS;
}
