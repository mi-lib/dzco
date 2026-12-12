#include <dzco/dz_sys.h>

/* tests of reading systems from ZTK files, in particular, of the failure cases. */

#define ZTKFILE "sys_ztk_test.ztk"

#define LIN_VALID "name: lin\ntype: linear\na: ( 2, 2 ) { 0, 1, -2, -3 }\nb: ( 2, 1 ) { 0, 1 }\nc: ( 1, 2 ) { 1, 0 }\nd: ( 1, 1 ) { 0 }\n"
#define LIN_MIMO  "name: mimo\ntype: linear\na: ( 2, 2 ) { 0, 1, -2, -3 }\nb: ( 2, 2 ) { 0, 1, 1, 0 }\nc: ( 3, 2 ) { 1, 0, 0, 1, 1, 1 }\nd: ( 3, 2 ) { 0, 0, 0, 0, 0, 2 }\n"
#define TF_VALID  "name: tf\ntype: tf\nnum: 0 { 1 }\nden: 2 { 2 3 1 }\n"
#define SUB_VALID "name: sub\ntype: subtr\nin: 2\n"

bool write_ztk(const char *str)
{
  FILE *fp;

  if( !( fp = fopen( ZTKFILE, "w" ) ) ) return false;
  fprintf( fp, "%s", str );
  fclose( fp );
  return true;
}

bool sys_is_cleared(dzSys *sys)
{
  return !zNamePtr(sys) && dzSysInputNum(sys) == 0 && !zArrayBuf(dzSysInput(sys)) &&
         !dzSysOutput(sys) && !sys->prp && !sys->com ? true : false;
}

/* read the first system of a ZTK file by dzSysFromZTK(). */
bool read_sys(dzSys *sys, const char *body)
{
  ZTK ztk;
  bool ret = false;

  if( !write_ztk( "[dzco::sys]\n" ) ) return false;
  { FILE *fp = fopen( ZTKFILE, "a" ); fprintf( fp, "%s", body ); fclose( fp ); }
  ZTKInit( &ztk );
  if( ZTKParse( &ztk, ZTKFILE ) && ZTKTagRewind( &ztk ) )
    ret = dzSysFromZTK( sys, &ztk ) ? true : false;
  ZTKDestroy( &ztk );
  return ret;
}

/* a system that fails to be read is left cleared. */
bool check_sys_fail(const char *body)
{
  dzSys sys;
  return !read_sys( &sys, body ) && sys_is_cleared( &sys );
}

/* an adder and a subtractor without the number of inputs have two inputs. */
bool assert_mi_default(void)
{
  dzSys sys;
  double u1 = 3.0, u2 = 2.0;
  bool ret;

  if( !read_sys( &sys, "name: add\ntype: adder\n" ) ) return false;
  dzSysInputPtr(&sys,0) = &u1;
  dzSysInputPtr(&sys,1) = &u2;
  ret = dzSysInputNum(&sys) == 2 && zIsTiny( zVecElemNC( dzSysUpdate( &sys, 0.01 ), 0 ) - 5.0 );
  dzSysDestroy( &sys );
  if( !read_sys( &sys, "name: sub\ntype: subtr\n" ) ) return false;
  dzSysInputPtr(&sys,0) = &u1;
  dzSysInputPtr(&sys,1) = &u2;
  ret = ret && dzSysInputNum(&sys) == 2 && zIsTiny( zVecElemNC( dzSysUpdate( &sys, 0.01 ), 0 ) - 1.0 );
  dzSysDestroy( &sys );
  return ret;
}

/* a limiter without limits passes the input through, which is also written and read again. */
bool assert_limiter_default(void)
{
  dzSysArray arr;
  dzSys *sys;
  double u;
  bool ret;

  if( !dzSysArrayAlloc( &arr, 1 ) ) return false;
  sys = zArrayElemNC(&arr,0);
  if( !read_sys( sys, "name: lim\ntype: limiter\n" ) ){
    zArrayFree( &arr );
    return false;
  }
  dzSysInputPtr(sys,0) = &u;
  u = 1.0e10;  ret = zIsTiny( zVecElemNC( dzSysUpdate( sys, 0.01 ), 0 ) - u );
  u = -1.0e10; ret = ret && zIsTiny( zVecElemNC( dzSysUpdate( sys, 0.01 ), 0 ) - u );
  dzSysInputPtr(sys,0) = NULL;
  /* write and read */
  ret = ret && dzSysArrayWriteZTK( &arr, ZTKFILE );
  dzSysArrayDestroy( &arr );
  if( !dzSysArrayReadZTK( &arr, ZTKFILE ) ) return false;
  dzSysInputPtr(zArrayElemNC(&arr,0),0) = &u;
  u = 1.0e10;  ret = ret && zIsTiny( zVecElemNC( dzSysUpdate( zArrayElemNC(&arr,0), 0.01 ), 0 ) - u );
  u = -1.0e10; ret = ret && zIsTiny( zVecElemNC( dzSysUpdate( zArrayElemNC(&arr,0), 0.01 ), 0 ) - u );
  dzSysArrayDestroy( &arr );
  return ret;
}

void assert_sys(void)
{
  dzSys sys;
  bool result_valid, result_fail;

  result_valid = read_sys( &sys, LIN_VALID ) && strcmp( zNamePtr(&sys), "lin" ) == 0;
  dzSysDestroy( &sys );
  result_valid = result_valid && read_sys( &sys, LIN_MIMO ) &&
                 dzSysInputNum(&sys) == 2 && dzSysOutputNum(&sys) == 3 &&
                 dzLinInputSize(dzSysLin(&sys)) == 2 && dzLinOutputSize(dzSysLin(&sys)) == 3;
  dzSysDestroy( &sys );
  result_valid = result_valid && read_sys( &sys, TF_VALID ) && strcmp( zNamePtr(&sys), "tf" ) == 0;
  dzSysDestroy( &sys );
  eprintf( "(error messages about invalid systems are expected to follow.)\n" );
  result_fail =
    check_sys_fail( "name: unknown\ntype: unknown\n" ) &&                        /* unknown type */
    check_sys_fail( "name: notype\ngain: 1.0\n" ) &&                             /* no type */
    check_sys_fail( "name: lin\ntype: linear\na: ( 1, 1 ) { -1 }\nd: ( 1, 1 ) { 2 }\n" ) && /* b and c lacking */
    check_sys_fail( "name: lin\ntype: linear\na: ( 2, 2 ) { 0, 1, -2, -3 }\nb: ( 1, 1 ) { 1 }\nc: ( 1, 2 ) { 1, 0 }\n" ) && /* size mismatch of b */
    check_sys_fail( "name: lin\ntype: linear\na: ( 2, 2 ) { 0, 1, -2, -3 }\nb: ( 2, 1 ) { 0, 1 }\nc: ( 1, 2 ) { 1, 0 }\nd: ( 2, 1 ) { 0, 0 }\n" ) && /* size mismatch of d */
    check_sys_fail( "name: lin\ntype: linear\n" ) &&                                /* no matrix */
    check_sys_fail( "name: tf\ntype: tf\nnum: 0 { 1 }\n" ) &&                    /* denominator lacking */
    check_sys_fail( "name: tf\ntype: tf\nnum: 3 { 1 1 1 1 }\nden: 1 { 1 1 }\n" ) && /* non-proper */
    check_sys_fail( "name: sol\ntype: SOL\nt1: 0\n" ) &&                         /* too short time constant */
    check_sys_fail( "name: adapt\ntype: adapt\ntimeconstant: 0\n" ) &&           /* too short time constant */
    check_sys_fail( "name: bw\ntype: butterworth\ndim: 0\n" ) &&                 /* zero order */
    check_sys_fail( "name: add\ntype: adder\nin: 1\n" ) &&                       /* only one input */
    check_sys_fail( "name: sub\ntype: subtr\nin: 0\n" );                         /* no input */
  zAssert( dzSysFromZTK (valid systems), result_valid );
  zAssert( dzSysFromZTK (adder and subtractor without the number of inputs), assert_mi_default() );
  zAssert( dzSysFromZTK (limiter without limits), assert_limiter_default() );
  zAssert( dzSysFromZTK (invalid systems), result_fail );
}

void assert_lin_tf(void)
{
  dzLin lin;
  dzTF tf;
  ZTK ztk;
  bool result_lin = false, result_tf = false;

  eprintf( "(an error message about size mismatch is expected to follow.)\n" );
  write_ztk( "[lin]\na: ( 2, 2 ) { 0, 1, -2, -3 }\nb: ( 1, 1 ) { 1 }\nc: ( 1, 2 ) { 1, 0 }\n" );
  ZTKInit( &ztk );
  if( ZTKParse( &ztk, ZTKFILE ) && ZTKTagRewind( &ztk ) )
    result_lin = !dzLinFromZTK( &lin, &ztk ) && !lin.a && !lin.b && !lin.c && !lin.d && !lin.x;
  ZTKDestroy( &ztk );
  write_ztk( "[tf]\nnum: 1 { 1 2 }\n" );
  ZTKInit( &ztk );
  if( ZTKParse( &ztk, ZTKFILE ) && ZTKTagRewind( &ztk ) )
    result_tf = !dzTFFromZTK( &tf, &ztk ) && !dzTFNum(&tf) && !dzTFDen(&tf);
  ZTKDestroy( &ztk );
  zAssert( dzLinFromZTK (size mismatch), result_lin );
  zAssert( dzTFFromZTK (denominator lacking), result_tf );
}

/* an array that fails to be read is left empty. */
bool check_array_fail(const char *str)
{
  dzSysArray arr;
  return write_ztk( str ) && !dzSysArrayReadZTK( &arr, ZTKFILE ) &&
         zArraySize(&arr) == 0 && !zArrayBuf(&arr) ? true : false;
}

void assert_array(void)
{
  dzSysArray arr;
  bool result_valid = false, result_fail;

  write_ztk( "[dzco::sys]\n" LIN_VALID "\n[dzco::sys]\n" TF_VALID "\n[dzco::sys]\n" SUB_VALID
             "\n[dzco::sys::connect]\nlin 0 sub 0\ntf 0 sub 1\n" );
  if( dzSysArrayReadZTK( &arr, ZTKFILE ) ){
    result_valid = zArraySize(&arr) == 3 &&
      dzSysInputElem(zArrayElemNC(&arr,2),0)->sp == zArrayElemNC(&arr,0) &&
      dzSysInputElem(zArrayElemNC(&arr,2),1)->sp == zArrayElemNC(&arr,1);
    dzSysArrayDestroy( &arr );
  }
  eprintf( "(error messages about invalid systems and connections are expected to follow.)\n" );
  result_fail =
    /* an invalid system after valid ones */
    check_array_fail( "[dzco::sys]\n" LIN_VALID "\n[dzco::sys]\n" TF_VALID
                      "\n[dzco::sys]\nname: lin2\ntype: linear\na: ( 1, 1 ) { -1 }\n" ) &&
    /* an invalid system between valid ones */
    check_array_fail( "[dzco::sys]\n" LIN_VALID "\n[dzco::sys]\nname: bw\ntype: butterworth\ndim: 0\n"
                      "\n[dzco::sys]\n" TF_VALID ) &&
    /* the first system is invalid */
    check_array_fail( "[dzco::sys]\nname: unknown\ntype: unknown\n\n[dzco::sys]\n" TF_VALID ) &&
    /* a connection to an unknown system */
    check_array_fail( "[dzco::sys]\n" LIN_VALID "\n[dzco::sys]\n" SUB_VALID
                      "\n[dzco::sys::connect]\nlin 0 sub 0\nunknown 0 sub 1\n" ) &&
    /* a connection to an invalid port */
    check_array_fail( "[dzco::sys]\n" LIN_VALID "\n[dzco::sys]\n" SUB_VALID
                      "\n[dzco::sys::connect]\nlin 0 sub 2\n" ) &&
    /* no system */
    check_array_fail( "[dzco::sys::connect]\n" ) &&
    /* a file that does not exist */
    ( remove( ZTKFILE ), !dzSysArrayReadZTK( &arr, ZTKFILE ) && zArraySize(&arr) == 0 );
  remove( ZTKFILE );
  zAssert( dzSysArrayReadZTK (valid systems and connections), result_valid );
  zAssert( dzSysArrayReadZTK (invalid systems or connections), result_fail );
}

/* a linear system with multiple inputs and outputs is written and read again. */
void assert_lin_mimo_write_read(void)
{
  dzSysArray arr, arr2;
  bool result = false;

  write_ztk( "[dzco::sys]\n" LIN_MIMO );
  if( dzSysArrayReadZTK( &arr, ZTKFILE ) ){
    if( dzSysArrayWriteZTK( &arr, ZTKFILE ) && dzSysArrayReadZTK( &arr2, ZTKFILE ) ){
      result = zArraySize(&arr2) == 1 &&
        dzLinEqual( dzSysLin(zArrayElemNC(&arr,0)), dzSysLin(zArrayElemNC(&arr2,0)) ) &&
        dzSysInputNum(zArrayElemNC(&arr2,0)) == 2 && dzSysOutputNum(zArrayElemNC(&arr2,0)) == 3;
      dzSysArrayDestroy( &arr2 );
    }
    dzSysArrayDestroy( &arr );
  }
  remove( ZTKFILE );
  zAssert( dzLinFPrintZTK + dzLinFromZTK (multiple inputs and outputs), result );
}

int main(void)
{
  assert_sys();
  assert_lin_mimo_write_read();
  assert_lin_tf();
  assert_array();
  return EXIT_SUCCESS;
}
