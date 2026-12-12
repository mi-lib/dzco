/* state feedback test (following Nakano and Mita's text) */
#include <dzco/dz_sys.h>

#define DT 0.001
#define STEP 4000

void set_sl(dzLin *sl)
{
#define DIM 2
  double a[] = {-1, 1,-4,-1 };
  double b[] = { 0, 1 };
  double c[] = { 1, 0 };
  zMatCopyArray( a, DIM, DIM, sl->a );
  zMatCopyArray( b, DIM, 1, sl->b );
  zMatCopyArray( c, 1, DIM, sl->c );
}

int main(void)
{
  dzSys s1, s2;
  double input1, input2;
  zMat f;
  zVec pole, u;
  double p[] = {-6,-7 };
  int i;

  dzSysLinAlloc( &s1, DIM, 1, 1 );
  set_sl( dzSysLin(&s1) );
  dzSysLinAlloc( &s2, DIM, 1, 1 );
  set_sl( dzSysLin(&s2) );
  pole = zVecCloneArray( p, DIM );
  f = zMatAlloc( 1, DIM );
  u = zVecAlloc( 1 );
  dzLinPoleAssign( dzSysLin(&s2), pole, f );
  dzSysInputPtr(&s1,0) = &input1;
  dzSysInputPtr(&s2,0) = &input2;
  zVecSetElemList( dzSysLin(&s1)->x, 1.0,-1.0 );
  zVecSetElemList( dzSysLin(&s2)->x, 1.0,-1.0 );

  input1 = input2 = 0;
  for( i=0; i<=STEP; i++ ){
    printf( "%f %f %f %f\n", zVecElem(dzSysLin(&s1)->x,0), zVecElem(dzSysLin(&s1)->x,1), zVecElem(dzSysLin(&s2)->x,0), zVecElem(dzSysLin(&s2)->x,1) );
    input2 = zVecElemNC( dzLinStateFeedback( dzSysLin(&s2), NULL, f, u ), 0 );
    dzSysUpdate( &s1, DT );
    dzSysUpdate( &s2, DT );
  }

  dzSysDestroy( &s1 );
  dzSysDestroy( &s2 );
  zVecFree( pole );
  zMatFree( f );
  zVecFree( u );
  return 0;
}
