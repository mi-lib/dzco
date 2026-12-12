#include <dzco/dz_sys.h>

/* tests of a zero-dimensional linear system y = D u, which is just a static gain. */

#define ZTKFILE "lin_zerodim_test.ztk"
#define N 10

/* input size, output size and the static gain D */
#define NU 3
#define NY 2
#define D_LIST 1.0, 2.0, 3.0, -4.0, -5.0, -6.0
#define D_ZTK "d: ( 2, 3 ) { 1, 2, 3, -4, -5, -6 }"

bool lin_is_zerodim(const dzLin *lin)
{
  return dzLinDim(lin) == 0 && !lin->a && !lin->b && !lin->c && !lin->x ? true : false;
}

bool lin_is_empty(const dzLin *lin)
{
  return lin_is_zerodim( lin ) && !lin->d ? true : false;
}

/* allocate a static gain with D. */
bool alloc_gain(dzLin *lin)
{
  zMat d;

  if( !dzLinAlloc( lin, 0, NU, NY ) ) return false;
  d = zMatCreateList( NY, NU, D_LIST );
  zMatCopy( d, lin->d );
  zMatFree( d );
  return true;
}

bool check_gain(const dzLin *lin)
{
  zMat d;
  bool ret;

  d = zMatCreateList( NY, NU, D_LIST );
  ret = lin_is_zerodim( lin ) && dzLinInputSize(lin) == NU && dzLinOutputSize(lin) == NY &&
        zMatEqual( lin->d, d, zTOL ) ? true : false;
  zMatFree( d );
  return ret;
}

void assert_alloc(void)
{
  dzLin lin;
  bool result_alloc, result_negative, result_destroy;

  result_alloc = dzLinAlloc( &lin, 0, NU, NY ) && lin_is_zerodim( &lin ) &&
                 dzLinInputSize(&lin) == NU && dzLinOutputSize(&lin) == NY && zMatIsTiny( lin.d );
  dzLinDestroy( &lin );
  result_destroy = lin_is_empty( &lin );
  eprintf( "(an error message about a negative dimension is expected to follow.)\n" );
  result_negative = !dzLinAlloc( &lin, -1, NU, NY ) && lin_is_empty( &lin );
  zAssert( dzLinAlloc (zero dimension), result_alloc );
  zAssert( dzLinDestroy (zero dimension), result_destroy );
  zAssert( dzLinAlloc (negative dimension), result_negative );
}

void assert_equal(void)
{
  dzLin lin1, lin2, lin3, lin4;
  bool result;

  alloc_gain( &lin1 );
  alloc_gain( &lin2 );
  dzLinAlloc( &lin3, 1, NU, NY ); zMatCopy( lin1.d, lin3.d );
  dzLinAlloc( &lin4, 0, NY, NU );
  result = dzLinEqual( &lin1, &lin2 );
  zMatElemNC(lin2.d,0,0) *= -1;
  result = result && !dzLinEqual( &lin1, &lin2 ) &&
           !dzLinEqual( &lin1, &lin3 ) && !dzLinEqual( &lin3, &lin1 ) &&
           !dzLinEqual( &lin1, &lin4 );
  dzLinDestroy( &lin1 );
  dzLinDestroy( &lin2 );
  dzLinDestroy( &lin3 );
  dzLinDestroy( &lin4 );
  zAssert( dzLinEqual (zero dimension), result );
}

void assert_update(void)
{
  dzLin lin;
  zMat k;
  zVec u, e, y, y_ans;
  int i;
  bool result_output = true, result_feedback = true;

  alloc_gain( &lin );
  k = zMatAlloc( 1, NY );
  u = zVecAlloc( NU );
  e = zVecAlloc( NY );
  y = zVecAlloc( NY );
  y_ans = zVecAlloc( NY );
  for( i=0; i<N; i++ ){
    zVecRandUniform( u, -10, 10 );
    zVecRandUniform( e, -1, 1 );
    dzLinStateUpdate( &lin, u, 0.01 );
    dzLinObsUpdate( &lin, k, u, e, 0.01 );
    zMulMatVec( lin.d, u, y_ans );
    if( !zVecEqual( dzLinOutput( &lin, u, y ), y_ans, zTOL ) ) result_output = false;
    if( !zVecIsTiny( dzLinStateFeedback( &lin, NULL, NULL, u ) ) ) result_feedback = false;
  }
  result_output = result_output && lin_is_zerodim( &lin );
  zMatFree( k );
  zVecFreeAtOnce( 4, u, e, y, y_ans );
  dzLinDestroy( &lin );
  zAssert( dzLinStateUpdate + dzLinObsUpdate + dzLinOutput (zero dimension), result_output );
  zAssert( dzLinStateFeedback (zero dimension), result_feedback );
}

void assert_analysis(void)
{
  dzLin lin;
  zMat m, mr;
  zVec v;
  bool result;

  alloc_gain( &lin );
  m = zMatAllocSqr( 1 );
  mr = zMatAllocSqr( NU );
  v = zVecAlloc( 1 );
  zVecSetElemNC( v, 0, 1.0 );
  eprintf( "(error messages about a zero-dimensional system are expected to follow.)\n" );
  result = !dzLinCtrlMat( &lin, m ) && !dzLinObsMat( &lin, m ) &&
           dzLinCtrlDet( &lin ) == 0 && dzLinObsDet( &lin ) == 0 &&
           !dzLinIsCtrl( &lin ) && !dzLinIsObs( &lin ) &&
           !dzLinCtrlCanon( &lin, m ) && !dzLinPoleAssign( &lin, v, m ) && !dzLinCreateObs( &lin, v, m ) &&
           !dzLinRiccatiSolve( &lin, m, mr, m ) && !dzLinLQR( &lin, v, v, m ) &&
           !dzLinStateFeedbackIsStable( &lin, m );
  zMatFree( m );
  zMatFree( mr );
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
  result_ctrl = dzTF2LinCtrlCanon( &tf, &lin ) && lin_is_zerodim( &lin ) &&
                dzLinInputSize(&lin) == 1 && dzLinOutputSize(&lin) == 1 && zIsTiny( zMatElemNC(lin.d,0,0) - 2.0 );
  dzLinDestroy( &lin );
  result_obs = dzTF2LinObsCanon( &tf, &lin ) && lin_is_zerodim( &lin ) &&
               dzLinInputSize(&lin) == 1 && dzLinOutputSize(&lin) == 1 && zIsTiny( zMatElemNC(lin.d,0,0) - 2.0 );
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
  fprintf( fp, "[dzco::sys]\nname: gain\ntype: linear\n%s\n", body );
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
  zMat d;
  bool result_write, result_read, result_partial, result_none;

  /* write and read */
  zArrayAlloc( &arr, dzSys, 1 );
  dzSysLinAlloc( zArrayElemNC(&arr,0), 0, NU, NY );
  zMatPutNC( dzSysLin(zArrayElemNC(&arr,0))->d, 0, 0, ( d = zMatCreateList( NY, NU, D_LIST ) ) );
  zMatFree( d );
  zNameSet( zArrayElemNC(&arr,0), "gain" );
  result_write = dzSysArrayWriteZTK( &arr, ZTKFILE ) ? true : false;
  dzSysArrayDestroy( &arr );
  result_write = result_write && read_lin_ztk( &arr ) &&
                 check_gain( dzSysLin(zArrayElemNC(&arr,0)) ) &&
                 dzSysInputNum(zArrayElemNC(&arr,0)) == NU && dzSysOutputNum(zArrayElemNC(&arr,0)) == NY;
  dzSysArrayDestroy( &arr );
  /* a system only with d */
  result_read = write_ztk( D_ZTK ) && read_lin_ztk( &arr ) &&
                check_gain( dzSysLin(zArrayElemNC(&arr,0)) );
  dzSysArrayDestroy( &arr );
  /* a system lacking some of a, b and c is not accepted */
  eprintf( "(error messages about lacking matrices are expected to follow.)\n" );
  result_partial = write_ztk( "a: ( 1, 1 ) { -1.0 }\n" D_ZTK ) && !read_lin_direct( &lin ) &&
                   lin_is_empty( &lin );
  /* a system without any matrix is not accepted */
  result_none = write_ztk( "" ) && !read_lin_direct( &lin ) && lin_is_empty( &lin );
  remove( ZTKFILE );
  zAssert( dzLinFPrintZTK + dzLinFromZTK (zero dimension), result_write );
  zAssert( dzLinFromZTK (only D), result_read );
  zAssert( dzLinFromZTK (lacking b and c), result_partial );
  zAssert( dzLinFromZTK (lacking all matrices), result_none );
}

void assert_sys(void)
{
  dzSys sys;
  double u[NU];
  zMat d;
  zVec uv, y;
  int i, j;
  bool result;

  result = dzSysLinAlloc( &sys, 0, NU, NY ) && lin_is_zerodim( dzSysLin(&sys) ) &&
           dzSysInputNum(&sys) == NU && dzSysOutputNum(&sys) == NY;
  d = zMatCreateList( NY, NU, D_LIST );
  zMatCopy( d, dzSysLin(&sys)->d );
  zMatFree( d );
  for( j=0; j<NU; j++ ) dzSysInputPtr(&sys,j) = &u[j];
  uv = zVecAlloc( NU );
  y = zVecAlloc( NY );
  dzSysRefresh( &sys );
  for( i=0; i<N; i++ ){
    for( j=0; j<NU; j++ ) zVecSetElemNC( uv, j, ( u[j] = zRandF(-10,10) ) );
    zMulMatVec( dzSysLin(&sys)->d, uv, y );
    if( !zVecEqual( dzSysUpdate( &sys, 0.01 ), y, zTOL ) ) result = false;
  }
  dzSysRefresh( &sys );
  dzSysDestroy( &sys );
  zVecFree( uv );
  zVecFree( y );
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
