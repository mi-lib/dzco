#include <dzco/dz_sys.h>

#define N 10
#define ZTKFILE "sys_destroy_test.ztk"

void sys_drive(dzSys *sys, double *in)
{
  int i;

  dzSysInputPtr(sys,0) = in;
  for( i=0; i<N; i++ ){
    *in = zRandF(-1,1);
    dzSysUpdate( sys, 0.01 );
  }
  dzSysInputPtr(sys,0) = NULL;
}

bool sys_is_cleared(dzSys *sys)
{
  return !zNamePtr(sys) && dzSysInputNum(sys) == 0 && !zArrayBuf(dzSysInput(sys)) &&
         !dzSysOutput(sys) && !sys->prp && !sys->com ? true : false;
}

dzSys *create_lin(dzSys *sys)
{
  dzLin *lin;

  if( !dzSysLinAlloc( sys, 2, 1, 1 ) ) return NULL;
  lin = dzSysLin(sys);
  zMatSetElemNC( lin->a, 0, 1, 1.0 );
  zMatSetElemNC( lin->a, 1, 0,-2.0 );
  zMatSetElemNC( lin->a, 1, 1,-3.0 );
  zMatSetElemNC( lin->b, 1, 0, 1.0 );
  zMatSetElemNC( lin->c, 0, 0, 1.0 );
  return sys;
}

/* a linear system with multiple inputs and outputs */
dzSys *create_lin_mimo(dzSys *sys)
{
  dzLin *lin;

  if( !dzSysLinAlloc( sys, 2, 2, 3 ) ) return NULL;
  lin = dzSysLin(sys);
  zMatSetElemNC( lin->a, 0, 1, 1.0 );
  zMatSetElemNC( lin->a, 1, 0,-2.0 );
  zMatSetElemNC( lin->a, 1, 1,-3.0 );
  zMatSetElemNC( lin->b, 1, 0, 1.0 );
  zMatSetElemNC( lin->b, 0, 1, 1.0 );
  zMatSetElemNC( lin->c, 0, 0, 1.0 );
  zMatSetElemNC( lin->c, 1, 1, 1.0 );
  zMatSetElemNC( lin->d, 2, 1, 1.0 );
  return sys;
}

/* a linear system created by a conversion from a transfer function into the empty instance */
dzSys *create_lin_from_tf(dzSys *sys)
{
  dzTF tf;

  if( !dzTFAlloc( &tf, 0, 2 ) ) return NULL;
  dzTFSetNumList( &tf, 1.0 );
  dzTFSetDenList( &tf, 2.0, 3.0, 1.0 );
  if( !dzSysLinAlloc( sys, -1, 1, 1 ) || !dzTF2LinCtrlCanon( &tf, dzSysLin(sys) ) ) sys = NULL;
  dzTFDestroy( &tf );
  return sys;
}

dzSys *create_tf(dzSys *sys)
{
  if( !dzSysTFAlloc( sys, 0, 2 ) ) return NULL;
  dzTFSetNumList( dzSysTF(sys), 1.0 );
  dzTFSetDenList( dzSysTF(sys), 2.0, 3.0, 1.0 );
  return sys;
}

/* a static gain */
dzSys *create_lin_gain(dzSys *sys)
{
  if( !dzSysLinAlloc( sys, 0, 1, 1 ) ) return NULL;
  zMatSetElemNC( dzSysLin(sys)->d, 0, 0, 2.0 );
  return sys;
}

dzSys *create_tf_gain(dzSys *sys)
{
  if( !dzSysTFAlloc( sys, 0, 0 ) ) return NULL;
  dzTFSetNumList( dzSysTF(sys), 3.0 );
  dzTFSetDenList( dzSysTF(sys), 1.5 );
  return sys;
}

/* the output of a static gain */
bool check_gain(dzSys *sys, double gain)
{
  double in = 0.5;

  dzSysInputPtr(sys,0) = &in;
  dzSysUpdate( sys, 0.01 );
  dzSysInputPtr(sys,0) = NULL;
  return zIsTiny( dzSysOutputVal(sys,0) - gain * in ) ? true : false;
}

dzSys *create_bw(dzSys *sys, uint dim)
{
  return dzSysBWCreate( sys, 10.0, dim );
}

bool check_destroy(dzSys *sys, double *in)
{
  zNameSet( sys, "test" );
  sys_drive( sys, in );
  dzSysDestroy( sys );
  return sys_is_cleared( sys );
}

void assert_destroy(void)
{
  dzSys sys;
  double in;
  bool result_lin, result_lin_mimo, result_lin_tf, result_tf, result_lin_gain, result_tf_gain, result_empty, result_bw_odd, result_bw_even;

  result_lin = create_lin( &sys ) && check_destroy( &sys, &in );
  result_lin_mimo = create_lin_mimo( &sys ) && check_destroy( &sys, &in );
  result_lin_tf = create_lin_from_tf( &sys ) && check_destroy( &sys, &in );
  result_tf = create_tf( &sys ) && check_destroy( &sys, &in );
  result_lin_gain = create_lin_gain( &sys ) && check_gain( &sys, 2.0 ) && check_destroy( &sys, &in );
  result_tf_gain = create_tf_gain( &sys ) && check_gain( &sys, 2.0 ) && check_destroy( &sys, &in );
  /* empty instances not created afterward */
  result_empty = dzSysLinAlloc( &sys, -1, 1, 1 ) && check_gain( &sys, 0 ) && check_destroy( &sys, &in ) &&
                 dzSysTFAlloc( &sys, -1, -1 ) && check_gain( &sys, 0 ) && check_destroy( &sys, &in );
  result_bw_odd = create_bw( &sys, 3 ) && check_destroy( &sys, &in );
  result_bw_even = create_bw( &sys, 4 ) && check_destroy( &sys, &in );
  zAssert( dzSysDestroy (linear system), result_lin );
  zAssert( dzSysDestroy (linear system with multiple inputs and outputs), result_lin_mimo );
  zAssert( dzSysDestroy (linear system converted from a transfer function), result_lin_tf );
  zAssert( dzSysDestroy (transfer function), result_tf );
  zAssert( dzSysDestroy (static gain of linear system), result_lin_gain );
  zAssert( dzSysDestroy (static gain of transfer function), result_tf_gain );
  zAssert( dzSysDestroy (empty linear system and transfer function), result_empty );
  zAssert( dzSysDestroy (Butterworth filter of odd order), result_bw_odd );
  zAssert( dzSysDestroy (Butterworth filter of even order), result_bw_even );
}

void assert_array_destroy(void)
{
  dzSysArray arr, arr_read;
  double in;
  int i;
  bool result_create = false, result_ztk = false;

  zArrayAlloc( &arr, dzSys, 5 );
  if( zArraySize(&arr) != 5 ||
      !create_lin( zArrayElemNC(&arr,0) ) ||
      !create_tf( zArrayElemNC(&arr,1) ) ||
      !create_bw( zArrayElemNC(&arr,2), 5 ) ||
      !create_lin_gain( zArrayElemNC(&arr,3) ) ||
      !create_tf_gain( zArrayElemNC(&arr,4) ) ){
    ZRUNERROR( "cannot create systems" );
    exit( EXIT_FAILURE );
  }
  for( i=0; i<zArraySize(&arr); i++ ){
    zNameSet( zArrayElemNC(&arr,i), "test" );
    sys_drive( zArrayElemNC(&arr,i), &in );
  }
  result_create = true;
  if( dzSysArrayWriteZTK( &arr, ZTKFILE ) &&
      dzSysArrayReadZTK( &arr_read, ZTKFILE ) ){
    result_ztk = zArraySize(&arr_read) == zArraySize(&arr) ? true : false;
    for( i=0; i<zArraySize(&arr_read); i++ )
      sys_drive( zArrayElemNC(&arr_read,i), &in );
    dzSysArrayDestroy( &arr_read );
  }
  remove( ZTKFILE );
  dzSysArrayDestroy( &arr );
  zAssert( dzSysArrayDestroy (created systems), result_create );
  zAssert( dzSysArrayDestroy (systems read from ZTK), result_ztk );
}

int main(void)
{
  zRandInit();
  assert_destroy();
  assert_array_destroy();
  return EXIT_SUCCESS;
}
