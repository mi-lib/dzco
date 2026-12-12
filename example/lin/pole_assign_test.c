#include <dzco/dz_lin.h>

#define DIM 5
#define TOL 1.0e-12

/* determinant of a matrix relative to the product of the norms of the row vectors, which is not greater
 * than one in magnitude by Hadamard's inequality, and is invariant to scaling of the matrix. */
double relative_det(zMat m)
{
  double scale = 1;
  int i;

  for( i=0; i<zMatRowSizeNC(m); i++ )
    scale *= zRawVecNorm( zMatRowBufNC(m,i), zMatColSizeNC(m) );
  return scale > 0 ? zMatDet( m ) / scale : 0;
}

/* check if the poles are the eigenvalues of A - B F, namely, if det( p I - ( A - B F ) ) = 0. */
void check(dzLin *c, zMat f, zVec pole)
{
  zMat tmp1, tmp2;
  int i, j;
  double det;
  int count;

  tmp1 = zMatAllocSqr( dzLinDim(c) );
  tmp2 = zMatAllocSqr( dzLinDim(c) );
  zMulMatMat( c->b, f, tmp1 );
  zMatSubDRC( tmp1, c->a );
  for( count=0, i=0; i<zVecSizeNC(pole); i++ ){
    zMatCopy( tmp1, tmp2 );
    for( j=0; j<zMatRowSizeNC(tmp2); j++ )
      zMatElemNC(tmp2,j,j) += zVecElemNC(pole,i);
    if( zIsTol( ( det = relative_det( tmp2 ) ), TOL ) ){
      count++;
    } else{
      printf( "found non-zero relative determinant %g.\n", det );
    }
  }
  printf( "%d/%d eigen values confirmed.\n", count, zVecSizeNC(pole) );
  zMatFree( tmp1 );
  zMatFree( tmp2 );
}

int main(void)
{
  dzLin sl;
  zMat f;
  zVec pole;
  int dim = DIM;

  zRandInit();
  dzLinAlloc( &sl, dim, 1, 1 );
  pole = zVecAlloc( dim );
  zMatRandUniform( sl.a, -10.0, 10.0 );
  zMatRandUniform( sl.b, -10.0, 10.0 );
  zMatRandUniform( sl.c, -10.0, 10.0 );
  zVecRandUniform( pole, -10.0, 10.0 );

  f = zMatAlloc( 1, dim );

  dzLinPoleAssign( &sl, pole, f );
  check( &sl, f, pole );

  dzLinDestroy( &sl );
  zVecFree( pole );
  zMatFree( f );
  return 0;
}
