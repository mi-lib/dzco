#include <dzco/dz_lin.h>

#define TEST 2

int main(void)
{
  dzLin lin;
#if TEST == 1
  double a[] = { 0, 1, -1, -1 };
  double b[] = { 0, 1 };
  double c[] = { 1, 0 };
  int n = 2;
#else
  double a[] = { 0, 1, 0, 1, 0, -1, 0, 0, 0 };
  double b[] = { 0, 0, 1 };
  double c[] = { 0, 0, 1 };
  int n = 3;
#endif
  zMat u;

  dzLinAlloc( &lin, n, 1, 1 );
  zMatCopyArray( a, n, n, lin.a );
  zMatCopyArray( b, n, 1, lin.b );
  zMatCopyArray( c, 1, n, lin.c );

  printf( ">>A<<\n" );
  zMatPrint( lin.a );
  printf( ">>B<<\n" );
  zMatPrint( lin.b );
  printf( ">>C<<\n" );
  zMatPrint( lin.c );
  u = zMatAllocSqr( n );
  printf( ">>Uc<<\n" );
  zMatPrint( dzLinCtrlMat( &lin, u ) );
  printf( ">>Uo<<\n" );
  zMatPrint( dzLinObsMat( &lin, u ) );
  zMatFree( u );
  eprintf( "controllable -> %s\n", zBoolStr(dzLinIsCtrl(&lin)) );
  eprintf( "observable -> %s\n", zBoolStr(dzLinIsObs(&lin)) );
  dzLinDestroy( &lin );
  return 0;
}
