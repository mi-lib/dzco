#include <dzco/dz_sys.h>

#define TOL 1.0e-10

/* a linear system described as a nonlinear system, where util is the linear system. */
zVec lin_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  dzLin *lin;
  zVec bu;

  lin = (dzLin *)util;
  zMulMatVecNC( lin->a, x, dx );
  bu = zVecAlloc( zVecSizeNC(dx) );
  zMulMatVecNC( lin->b, u, bu );
  zVecAddNCDRC( dx, bu );
  zVecFree( bu );
  return dx;
}

zMat lin_fx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  return zMatCopyNC( ((dzLin *)util)->a, jac );
}

zMat lin_hx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  return zMatCopyNC( ((dzLin *)util)->c, jac );
}

/* y = C x + D u computed from x given. */
zVec lin_output(dzLin *lin, const zVec x, const zVec u, zVec y)
{
  zVec du;

  du = zVecAlloc( zVecSizeNC(y) );
  zMulMatVecNC( lin->c, x, y );
  zMulMatVecNC( lin->d, u, du );
  zVecAddNCDRC( y, du );
  zVecFree( du );
  return y;
}

zVec lin_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  return lin_output( (dzLin *)util, x, u, y );
}

dzNLinCom lin_com = { lin_f, lin_h, lin_fx, lin_hx };

#define N 3
#define M 2
#define P 2

void create_lin(dzLin *lin)
{
  dzLinAlloc( lin, N, M, P );
  zMatRandUniform( lin->a, -1, 1 );
  zMatRandUniform( lin->b, -1, 1 );
  zMatRandUniform( lin->c, -1, 1 );
  zMatRandUniform( lin->d, -1, 1 );
}

/* a linear system described as a nonlinear system responds identically to dzLin. */
bool assert_lin_equiv(void)
{
  dzLin lin;
  dzNLin nlin;
  dzNLinCom com = { lin_f, lin_h, NULL, NULL };
  zVec u, y1, y2;
  int i, k;
  bool result = true;

  for( k=0; k<10; k++ ){
    create_lin( &lin );
    dzNLinAlloc( &nlin, &com, &lin, N, M, P );
    zVecRandUniform( lin.x, -1, 1 );
    zVecCopy( lin.x, nlin.x );
    u = zVecAlloc( M );
    y1 = zVecAlloc( P );
    y2 = zVecAlloc( P );
    for( i=0; i<1000; i++ ){
      zVecSetElemNC( u, 0, sin( 0.01*i ) );
      zVecSetElemNC( u, 1, i < 500 ? 1 : -1 );
      dzLinStateUpdate( &lin, u, 0.01 );
      dzNLinStateUpdate( &nlin, 0.01*i, u, 0.01 );
      dzLinOutput( &lin, u, y1 );
      dzNLinOutput( &nlin, 0.01*(i+1), nlin.x, u, y2 );
      if( !zVecEqual( lin.x, nlin.x, TOL ) || !zVecEqual( y1, y2, TOL ) ){
        eprintf( "step %d: state difference = %g, output difference = %g\n", i, zVecDist( lin.x, nlin.x ), zVecDist( y1, y2 ) );
        result = false;
        break;
      }
    }
    zVecFreeAtOnce( 3, u, y1, y2 );
    dzNLinDestroy( &nlin );
    dzLinDestroy( &lin );
  }
  return result;
}

/* a test nonlinear system with three states, one input and two outputs. */
zVec test_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  double *v;

  v = zVecBufNC(x);
  zVecSetElemNC( dx, 0, sin( v[0] ) * v[1] + zVecElemNC(u,0) );
  zVecSetElemNC( dx, 1, exp( v[1] ) - v[2]*v[2] * cos( t ) );
  zVecSetElemNC( dx, 2, v[0] * v[2] * zVecElemNC(u,0) - t * v[1] );
  return dx;
}

zVec test_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  double *v;

  v = zVecBufNC(x);
  zVecSetElemNC( y, 0, v[0]*v[0] + v[1] * v[2] );
  zVecSetElemNC( y, 1, atan( v[2] ) * ( 1 + t ) + zVecElemNC(u,0) );
  return y;
}

zMat test_fx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  double *v;

  v = zVecBufNC(x);
  zMatSetElemList( jac,
    cos( v[0] ) * v[1], sin( v[0] ), 0.0,
    0.0, exp( v[1] ), -2 * v[2] * cos( t ),
    v[2] * zVecElemNC(u,0), -t, v[0] * zVecElemNC(u,0) );
  return jac;
}

zMat test_hx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  double *v;

  v = zVecBufNC(x);
  zMatSetElemList( jac,
    2 * v[0], v[2], v[1],
    0.0, 0.0, ( 1 + t ) / ( 1 + v[2]*v[2] ) );
  return jac;
}

double mat_dist(zMat m1, zMat m2)
{
  double d = 0;
  int i;

  for( i=0; i<zMatRowSizeNC(m1)*zMatColSizeNC(m1); i++ )
    d += zSqr( zMatBufNC(m1)[i] - zMatBufNC(m2)[i] );
  return sqrt( d );
}

/* numerical Jacobian matrices by the central difference coincide with the analytical ones. */
bool assert_jacobi(void)
{
  dzNLin nlin_a, nlin_n;
  dzNLinCom com_a = { test_f, test_h, test_fx, test_hx };
  dzNLinCom com_n = { test_f, test_h, NULL, NULL };
  zVec x, u;
  zMat fx_a, fx_n, hx_a, hx_n;
  double t, err, errmax = 0;
  int k;
  bool result = true;

  dzNLinAlloc( &nlin_a, &com_a, NULL, 3, 1, 2 );
  dzNLinAlloc( &nlin_n, &com_n, NULL, 3, 1, 2 );
  x = zVecAlloc( 3 );
  u = zVecAlloc( 1 );
  fx_a = zMatAllocSqr( 3 );
  fx_n = zMatAllocSqr( 3 );
  hx_a = zMatAlloc( 2, 3 );
  hx_n = zMatAlloc( 2, 3 );
  for( k=0; k<1000; k++ ){
    t = zRandF( 0, 10 );
    zVecRandUniform( x, -2, 2 );
    zVecRandUniform( u, -2, 2 );
    dzNLinStateJacobi( &nlin_a, t, x, u, fx_a );
    dzNLinStateJacobi( &nlin_n, t, x, u, fx_n );
    dzNLinOutputJacobi( &nlin_a, t, x, u, hx_a );
    dzNLinOutputJacobi( &nlin_n, t, x, u, hx_n );
    /* the error of the central difference is relative to the magnitude of the Jacobian matrix */
    err = zMax( mat_dist( fx_a, fx_n ) / zMax( 1, zMatNorm( fx_a ) ), mat_dist( hx_a, hx_n ) / zMax( 1, zMatNorm( hx_a ) ) );
    if( err > errmax ) errmax = err;
  }
  if( errmax > 1.0e-8 ){
    eprintf( "maximum relative error of the numerical Jacobian matrices = %g\n", errmax );
    result = false;
  }
  zVecFreeAtOnce( 2, x, u );
  zMatFreeAtOnce( 4, fx_a, fx_n, hx_a, hx_n );
  dzNLinDestroy( &nlin_a );
  dzNLinDestroy( &nlin_n );
  return result;
}

/* an analytical Jacobian matrix given by users is used if any. */
bool assert_jacobi_given(void)
{
  dzLin lin;
  dzNLin nlin;
  zVec x, u;
  zMat fx, hx;
  bool result;

  create_lin( &lin );
  dzNLinAlloc( &nlin, &lin_com, &lin, N, M, P );
  x = zVecAlloc( N ); zVecRandUniform( x, -1, 1 );
  u = zVecAlloc( M ); zVecRandUniform( u, -1, 1 );
  fx = zMatAllocSqr( N );
  hx = zMatAlloc( P, N );
  dzNLinStateJacobi( &nlin, 0, x, u, fx );
  dzNLinOutputJacobi( &nlin, 0, x, u, hx );
  result = zMatEqual( fx, lin.a, 0 ) && zMatEqual( hx, lin.c, 0 );
  zVecFreeAtOnce( 2, x, u );
  zMatFreeAtOnce( 2, fx, hx );
  dzNLinDestroy( &nlin );
  dzLinDestroy( &lin );
  return result;
}

/* dx = cos t, of which the solution is x = sin t, without input. */
zVec cos_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  if( u ) return NULL; /* the input has to be the null pointer */
  zVecSetElemNC( dx, 0, cos( t ) );
  return dx;
}

zVec cos_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, zVecElemNC(x,0) - sin( t ) ); /* zero if exact */
  return y;
}

dzNLinCom cos_com = { cos_f, cos_h, NULL, NULL };

/* the time is passed to the state equation, and a system without input works. */
bool assert_time_varying(void)
{
  dzNLin nlin;
  zVec y;
  int i;
  bool result = true;

  dzNLinAlloc( &nlin, &cos_com, NULL, 1, 0, 1 );
  y = zVecAlloc( 1 );
  zVecSetElemNC( nlin.x, 0, sin( 1.0 ) ); /* start from t = 1 */
  for( i=0; i<1000; i++ ){
    dzNLinStateUpdate( &nlin, 1.0 + 0.01*i, NULL, 0.01 );
    dzNLinOutput( &nlin, 1.0 + 0.01*(i+1), nlin.x, NULL, y );
    if( !zIsTol( zVecElemNC(y,0), 1.0e-9 ) ){
      eprintf( "t = %g: error = %g\n", 1.0 + 0.01*(i+1), zVecElemNC(y,0) );
      result = false;
      break;
    }
  }
  zVecFree( y );
  dzNLinDestroy( &nlin );
  return result;
}

/* invalid sizes and lacking methods. */
bool assert_alloc(void)
{
  dzNLin nlin;
  dzNLinCom com_nof = { NULL, test_h, NULL, NULL };
  dzNLinCom com_noh = { test_f, NULL, NULL, NULL };
  dzSys sys;
  bool result = true;

  eprintf( "(error messages about invalid nonlinear systems are expected to follow.)\n" );
  if( dzNLinAlloc( &nlin, &cos_com, NULL, 0, 0, 1 ) || nlin.x || nlin.com ) result = false;
  if( dzNLinAlloc( &nlin, &cos_com, NULL, 1,-1, 1 ) || nlin.x || nlin.com ) result = false;
  if( dzNLinAlloc( &nlin, &cos_com, NULL, 1, 0, 0 ) || nlin.x || nlin.com ) result = false;
  if( dzNLinAlloc( &nlin, NULL, NULL, 1, 0, 1 ) || nlin.x ) result = false;
  if( dzNLinAlloc( &nlin, &com_nof, NULL, 3, 1, 2 ) || nlin.x ) result = false;
  if( dzNLinAlloc( &nlin, &com_noh, NULL, 3, 1, 2 ) || nlin.x ) result = false;
  if( dzSysNLinAlloc( &sys, &cos_com, NULL, 0, 0, 1 ) || sys.prp || sys.com || dzSysOutput(&sys) ) result = false;
  /* default */
  if( !dzNLinAlloc( &nlin, &cos_com, NULL, 2, 0, 1 ) ||
      !zVecIsTiny( nlin.x ) || dzNLinDim(&nlin) != 2 || dzNLinInputSize(&nlin) != 0 || dzNLinOutputSize(&nlin) != 1 || nlin._u )
    result = false;
  dzNLinDestroy( &nlin );
  if( nlin.x || nlin.com ) result = false;
  return result;
}

/* dzSysNLin of a linear system responds identically to dzSysLin. */
bool assert_sys(void)
{
  dzSys sys_lin, sys_nlin;
  dzLin lin;
  double input[M] = { 0, 0 };
  int i, j;
  bool result = true;

  create_lin( &lin );
  dzSysLinAlloc( &sys_lin, N, M, P );
  zMatCopy( lin.a, dzSysLin(&sys_lin)->a );
  zMatCopy( lin.b, dzSysLin(&sys_lin)->b );
  zMatCopy( lin.c, dzSysLin(&sys_lin)->c );
  zMatCopy( lin.d, dzSysLin(&sys_lin)->d );
  dzSysNLinAlloc( &sys_nlin, &lin_com, &lin, N, M, P );
  if( strcmp( sys_nlin.com->typestr, "nonlinear" ) != 0 ) result = false;
  for( j=0; j<M; j++ ){
    dzSysInputPtr(&sys_lin,j) = &input[j];
    dzSysInputPtr(&sys_nlin,j) = &input[j];
  }
  zVecRandUniform( dzSysNLinInitState(&sys_nlin), -1, 1 );
  dzSysRefresh( &sys_nlin );
  zVecCopy( dzSysNLinInitState(&sys_nlin), dzSysLin(&sys_lin)->x );
  for( i=0; i<500; i++ ){
    input[0] = cos( 0.01*i );
    input[1] = i % 100 < 50 ? 1 : 0;
    dzSysUpdate( &sys_lin, 0.01 );
    dzSysUpdate( &sys_nlin, 0.01 );
    if( !zVecEqual( dzSysLin(&sys_lin)->x, dzSysNLin(&sys_nlin)->x, TOL ) ||
        !zVecEqual( dzSysOutput(&sys_lin), dzSysOutput(&sys_nlin), TOL ) ){
      eprintf( "step %d: state difference = %g\n", i, zVecDist( dzSysLin(&sys_lin)->x, dzSysNLin(&sys_nlin)->x ) );
      result = false;
      break;
    }
  }
  if( !zIsTol( dzSysNLinTime(&sys_nlin) - 5.0, 1.0e-12 ) ) result = false;
  dzSysRefresh( &sys_nlin );
  if( !zVecEqual( dzSysNLin(&sys_nlin)->x, dzSysNLinInitState(&sys_nlin), 0 ) ||
      dzSysNLinTime(&sys_nlin) != 0 || !zVecIsTiny( dzSysOutput(&sys_nlin) ) ) result = false;
  dzSysDestroy( &sys_lin );
  dzSysDestroy( &sys_nlin );
  dzLinDestroy( &lin );
  return result;
}

/* a system without input. */
bool assert_sys_noinput(void)
{
  dzSys sys;
  int i;
  bool result = true;

  if( !dzSysNLinAlloc( &sys, &cos_com, NULL, 1, 0, 1 ) ) return false;
  if( dzSysInputNum(&sys) != 0 ) result = false;
  for( i=0; i<300; i++ ){
    dzSysUpdate( &sys, 0.01 ); /* x = sin t from t = 0 */
    if( !zIsTol( zVecElemNC(dzSysOutput(&sys),0), 1.0e-9 ) ){
      result = false;
      break;
    }
  }
  dzSysDestroy( &sys );
  return result;
}

int main(int argc, char *argv[])
{
  zRandInit();
  zAssert( dzNLinStateUpdate + dzNLinOutput (linear system), assert_lin_equiv() );
  zAssert( dzNLinStateJacobi + dzNLinOutputJacobi (numerical), assert_jacobi() );
  zAssert( dzNLinStateJacobi + dzNLinOutputJacobi (given), assert_jacobi_given() );
  zAssert( dzNLinStateUpdate (time-varying system without input), assert_time_varying() );
  zAssert( dzNLinAlloc + dzNLinDestroy, assert_alloc() );
  zAssert( dzSysNLinAlloc + dzSysUpdate + dzSysRefresh, assert_sys() );
  zAssert( dzSysNLinAlloc + dzSysUpdate (without input), assert_sys_noinput() );
  return 0;
}
