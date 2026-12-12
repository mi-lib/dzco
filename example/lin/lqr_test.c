#include <dzco/dz_sys.h>

#define DT 0.01
#define STEP 3000

#define DIM 2

dzSys sys;
double input;

void sys_create(void)
{
  dzLin *lin;

  dzSysLinAlloc( &sys, DIM, 1, 1 );
  lin = dzSysLin(&sys);
  zMatSetElem( lin->a, 0, 1, 1 ); /* transition matrix */
  zMatSetElem( lin->a, 1, 0,-2 );
  zMatSetElem( lin->a, 1, 1,-3 );
  zMatSetElem( lin->b, 1, 0, 1 ); /* input coefficient matrix */
  zMatSetElem( lin->c, 0, 0, 1 ); /* output coefficient matrix */
  if( !dzLinIsCtrl( lin ) ){
    ZRUNERROR( "system uncontrollable" );
    exit( 1 );
  }
  dzSysInputPtr(&sys,0) = &input;
}

/* regulator gains */
zMat opt_gain;

#define Q1 5.0  /* weight for position regulation */
#define Q2 5.0  /* weight for velocity regulation */
#define R  1.0  /* weight for cart driving force */

void reg_create(void)
{
  zVec q, r;

  q = zVecCreateList( DIM, Q1, Q2 );
  r = zVecCreateList( 1, R );
  opt_gain = zMatAlloc( 1, DIM );
  if( !dzLinLQR( dzSysLin(&sys), q, r, opt_gain ) ) exit( 1 );
  /* answer: [ 1 1 ] */
  zMatFPrint( stderr, opt_gain );
  zVecFree( q );
  zVecFree( r );
}

/* main loop */
int main(int argc, char *argv[])
{
  int i;
  zVec ref, u;

  sys_create();
  reg_create();
  ref = zVecAlloc( DIM );
  u = zVecAlloc( 1 );
  if( argc > 1 ) zVecSetElem( dzSysLin(&sys)->x, 0, atof(argv[1]) );
  for( i=0; i<STEP; i++ ){
    printf( "%g %g %g %g\n", input, zVecElem(ref,0), zVecElem(dzSysLin(&sys)->x,0), dzSysOutputVal(&sys,0) );
    input = zVecElemNC( dzLinStateFeedback( dzSysLin(&sys), ref, opt_gain, u ), 0 );
    dzSysUpdate( &sys, DT );
  }
  zMatFree( opt_gain );
  dzSysDestroy( &sys );
  zVecFree( ref );
  zVecFree( u );
  return 0;
}
