#include <dzco/dz_lin.h>
#include <dzco/dz_sys.h>

#define TOL ( 1.0e-7 ) /* tolerance to compare values */

bool is_equal(double v1, double v2)
{
  bool ret;
  ret = ( zIsTol(v1,TOL) && zIsTol(v2,TOL) ) ||
        zIsTol( v1/v2 - 1.0, TOL ) ? true : false;
  return ret;
}

bool complex_is_equal(zComplex *c1, zComplex *c2)
{
  return is_equal( c1->re, c2->re ) && is_equal( c1->im, c2->im ) ? true : false;
}

bool cval_set_is_included(zCVec v, zComplex *val)
{
  int i;
  bool ret = false;

  for( i=0; i<zCVecSizeNC(v); i++ ){
    if( complex_is_equal( val, zCVecElemNC(v,i) ) ) ret = true;
  }
  return ret;
}

bool cval_set_equal(zCVec v1, zCVec v2)
{
  int i;
  bool ret = true;

  for( i=0; i<zCVecSizeNC(v2); i++ )
    if( !cval_set_is_included( v1, zCVecElemNC(v2,i) ) ) ret = false;
  for( i=0; i<zCVecSizeNC(v1); i++ )
    if( !cval_set_is_included( v2, zCVecElemNC(v1,i) ) ) ret = false;
  return ret;
}

#define NUM_ZEROS 2
#define NUM_POLES 5

void assert_tf_zeropole(void)
{
  zCVec zero_src, pole_src;
  dzTF tf;

  zero_src = zCVecAlloc( NUM_ZEROS );
  pole_src = zCVecAlloc( NUM_POLES );

  zComplexCreate( zCVecElemNC(zero_src,0), zRandF(-10,0), 0 );
  zComplexCreate( zCVecElemNC(zero_src,1), zRandF(0,10), 0 );
  zComplexCreate( zCVecElemNC(pole_src,0), zRandF(-10,0), 0 );
  zComplexCreate( zCVecElemNC(pole_src,1), zRandF(-10,0), zRandF(-10,10) );
  zComplexConj( zCVecElemNC(pole_src,1), zCVecElemNC(pole_src,2) );
  zComplexCreate( zCVecElemNC(pole_src,3), zRandF(-10,0), zRandF(-10,10) );
  zComplexConj( zCVecElemNC(pole_src,3), zCVecElemNC(pole_src,4) );

  dzTFCreateZeroPole( &tf, zero_src, pole_src, zRandF(0.1,5) );
  dzTFZeroPole( &tf );

  zAssert( dzTFCreateZeroPole + dzTFZeroPole,
    cval_set_equal( zero_src, dzTFZero(&tf) ) &&
    cval_set_equal( pole_src, dzTFPole(&tf) ) );

  dzTFDestroy( &tf );
  zCVecFree( zero_src );
  zCVecFree( pole_src );
}

void assert_tf_connect(void)
{
  dzTF tf1, tf2, tf;
  bool result;

  dzTFInit( &tf );
  dzTFAlloc( &tf1, 2, 3 );
  dzTFAlloc( &tf2, 2, 3 );
  dzTFSetNumList( &tf1, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  dzTFSetDenList( &tf1, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  dzTFSetNumList( &tf2, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  dzTFSetDenList( &tf2, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  dzTFNum(&tf) = zPexMul( dzTFNum(&tf1), dzTFNum(&tf2) );
  dzTFDen(&tf) = zPexMul( dzTFDen(&tf1), dzTFDen(&tf2) );
  dzTFConnect( &tf1, &tf2 );
  result = zPexEqual(dzTFNum(&tf),dzTFNum(&tf1),zTOL) && zPexEqual(dzTFDen(&tf),dzTFDen(&tf1),zTOL);
  dzTFDestroy( &tf  );
  dzTFDestroy( &tf1 );
  dzTFDestroy( &tf2 );
  zAssert( dzTFConnect, result );
}

/* zeros and poles of a transfer function with a double pole, a triple zero, and a pair of complex poles,
 * namely, (s+2)^3 / ( (s+1)^2 (s^2+2s+5) ), classified into real and complex values. */
void assert_tf_zeropole_reim(void)
{
  dzTF tf;
  zVec zero1 = NULL, pole1 = NULL;
  zCVec zero2 = NULL, pole2 = NULL;
  int i;
  bool result = true;

  dzTFInit( &tf );
  dzTFAlloc( &tf, 3, 4 );
  dzTFSetNumList( &tf, 8.0, 12.0, 6.0, 1.0 );
  dzTFSetDenList( &tf, 5.0, 12.0, 10.0, 4.0, 1.0 );
  if( !dzTFZeroPoleReImDefault( &tf, &zero1, &zero2, &pole1, &pole2 ) ||
      !zero1 || zVecSizeNC(zero1) != 3 || zero2 ||
      !pole1 || zVecSizeNC(pole1) != 2 || !pole2 || zCVecSizeNC(pole2) != 2 ) result = false;
  for( i=0; result && i<3; i++ )
    if( !zIsTol( zVecElemNC(zero1,i) + 2, 1.0e-4 ) ) result = false;
  for( i=0; result && i<2; i++ )
    if( !zIsTol( zVecElemNC(pole1,i) + 1, 1.0e-6 ) ) result = false;
  zVecFree( zero1 );
  zCVecFree( zero2 );
  zVecFree( pole1 );
  zCVecFree( pole2 );
  dzTFDestroy( &tf );
  zAssert( dzTFZeroPoleReImDefault, result );
}

/* a polynomial with random negative real roots in [-5,-0.5] multiplied by a random gain */
zPex create_stable_pex(int dim)
{
  zPex pex, factor, tmp;
  int i;

  pex = zPexAlloc( 0 );
  factor = zPexAlloc( 1 );
  zPexSetCoeff( pex, 0, zRandF(0.5,2) );
  zPexSetCoeff( factor, 1, 1.0 );
  for( i=0; i<dim; i++ ){
    zPexSetCoeff( factor, 0, zRandF(0.5,5) );
    tmp = zPexMul( pex, factor );
    zPexFree( pex );
    pex = tmp;
  }
  zPexFree( factor );
  return pex;
}

/* compare the state update of a transfer function with that of the linear system converted from it. */
bool check_tf_state(dzTF *tf, int step)
{
  dzLin lin;
  zVec u, y;
  double dt = 0.001;
  int i;
  bool ret = true;

  if( !dzTF2LinCtrlCanon( tf, &lin ) ) return false;
  if( !dzTFIsProper( tf ) || !dzTFStateZero( tf ) ){
    dzLinDestroy( &lin );
    return false;
  }
  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  for( i=0; i<step; i++ ){
    zVecSetElemNC( u, 0, zRandF(-1,1) );
    dzLinStateUpdate( &lin, u, dt );
    dzTFStateUpdate( tf, zVecElemNC(u,0), dt );
    dzLinOutput( &lin, u, y );
    if( !zIsTol( dzTFOutput( tf, zVecElemNC(u,0) ) - zVecElemNC(y,0), 1.0e-10 * ( 1 + fabs( zVecElemNC(y,0) ) ) ) ) ret = false;
  }
  zVecFree( u );
  zVecFree( y );
  dzLinDestroy( &lin );
  return ret;
}

#define N_STATE 100
void assert_tf_state(void)
{
  dzTF tf, ctf;
  int i, n, m;
  bool result_strict = true, result_nonstrict = true, result_gain, result_connect = true, result_nonproper;

  for( i=0; i<N_STATE; i++ ){
    dzTFInit( &tf );
    n = zRandI( 1, 5 );
    m = zRandI( 0, n );
    dzTFSetNum( &tf, create_stable_pex( m ) );
    dzTFSetDen( &tf, create_stable_pex( n ) );
    if( !check_tf_state( &tf, 100 ) ){
      if( m < n ) result_strict = false; else result_nonstrict = false;
    }
    /* the degree of the denominator is changed after the state is allocated */
    dzTFInit( &ctf );
    dzTFSetNum( &ctf, create_stable_pex( 0 ) );
    dzTFSetDen( &ctf, create_stable_pex( zRandI( 1, 3 ) ) );
    dzTFConnect( &tf, &ctf );
    dzTFStateUpdate( &tf, 1.0, 0.001 ); /* reallocate the state */
    if( !check_tf_state( &tf, 100 ) ) result_connect = false;
    dzTFDestroy( &ctf );
    dzTFDestroy( &tf );
  }
  /* static gain */
  dzTFAlloc( &tf, 0, 0 );
  dzTFSetNumList( &tf, 3.0 );
  dzTFSetDenList( &tf, 2.0 );
  result_gain = dzTFIsProper( &tf ) && dzTFStateZero( &tf );
  dzTFStateUpdate( &tf, 4.0, 0.001 );
  result_gain = result_gain && zIsTiny( dzTFOutput( &tf, 4.0 ) - 6.0 );
  dzTFDestroy( &tf );
  /* non-proper system */
  dzTFAlloc( &tf, 2, 1 );
  dzTFSetNumList( &tf, 1.0, 1.0, 1.0 );
  dzTFSetDenList( &tf, 1.0, 1.0 );
  eprintf( "(an error message about a non-proper system is expected to follow.)\n" );
  result_nonproper = !dzTFIsProper( &tf );
  dzTFDestroy( &tf );

  zAssert( dzTFStateUpdate + dzTFOutput (strictly proper), result_strict );
  zAssert( dzTFStateUpdate + dzTFOutput (non-strictly proper), result_nonstrict );
  zAssert( dzTFStateUpdate + dzTFOutput (change of the denominator degree), result_connect );
  zAssert( dzTFStateUpdate + dzTFOutput (static gain), result_gain );
  zAssert( dzTFIsProper (non-proper system), result_nonproper );
}

void assert_tf_alloc_negative(void)
{
  dzTF tf;
  dzSys sys;
  bool result_tf, result_sys;

  eprintf( "(error messages about negative degrees are expected to follow.)\n" );
  result_tf = !dzTFAlloc( &tf, -1, 2 ) && !dzTFNum(&tf) && !dzTFDen(&tf) &&
              !dzTFAlloc( &tf, 0, -2 ) && !dzTFNum(&tf) && !dzTFDen(&tf);
  /* a negative degree of the denominator means an empty instance for dzSysTFAlloc() */
  result_sys = !dzSysTFAlloc( &sys, -1, 2 );
  if( dzSysTFAlloc( &sys, -1, -1 ) ){
    result_sys = result_sys && !dzTFNum(dzSysTF(&sys)) && !dzTFDen(dzSysTF(&sys));
    dzSysDestroy( &sys );
  } else
    result_sys = false;
  zAssert( dzTFAlloc (negative degree), result_tf );
  zAssert( dzSysTFAlloc (negative degree), result_sys );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_tf_zeropole();
  assert_tf_connect();
  assert_tf_zeropole_reim();
  assert_tf_state();
  assert_tf_alloc_negative();
  return 0;
}
