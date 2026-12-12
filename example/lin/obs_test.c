/* observer test (following Nakano and Mita's text) */
#include <dzco/dz_sys.h>

#define DT 0.001
#define STEP 3000

#define DIM 2

void set_sl(dzLin *lin)
{
  zMatSetElem( lin->a, 0, 1, 1 );
  zMatSetElem( lin->a, 1, 1,-1 );
  zMatSetElem( lin->b, 1, 0, 1 );
  zMatSetElem( lin->c, 0, 0, 1 );
}

void create_obs(dzLin *lin, zMat k)
{
  zVec pole;

  pole = zVecCreateList( DIM, -4.0, -5.0 );
  if( !dzLinCreateObs( lin, pole, k ) ) exit( 1 );
  zVecFree( pole );
}

void output(dzLin *l1, dzLin *l2)
{
  printf( "%f %f %f %f\n", zVecElem(l1->x,0), zVecElem(l1->x,1), zVecElem(l2->x,0), zVecElem(l2->x,1) );
}

/* main loop */
#define THETA0 1.0
int main(int argc, char *argv[])
{
  dzLin sl2;
  dzSys sys;
  double input = 1.0;
  int i;
  zMat k; /* observer gain */
  zVec u, y, e;

  dzSysLinAlloc( &sys, DIM, 1, 1 );
  set_sl( dzSysLin(&sys) );
  dzLinAlloc( &sl2, DIM, 1, 1 ); /* observer */
  set_sl( &sl2 );
  dzSysInputPtr(&sys,0) = &input;
  k = zMatAlloc( DIM, 1 );
  u = zVecCreateList( 1, input );
  y = zVecAlloc( 1 );
  e = zVecAlloc( 1 );
  create_obs( &sl2, k ); /* answer = [8 12] */
  zVecSetElem( sl2.x, 1, 1.0 );

  for( i=0; i<STEP; i++ ){
    output( dzSysLin(&sys), &sl2 );
    dzSysUpdate( &sys, DT );
    dzLinOutput( &sl2, u, y );
    zVecSub( y, dzSysOutput(&sys), e );
    dzLinObsUpdate( &sl2, k, u, e, DT );
  }
  dzSysDestroy( &sys );
  dzLinDestroy( &sl2 );
  zMatFree( k );
  zVecFreeAtOnce( 3, u, y, e );
  return 0;
}
