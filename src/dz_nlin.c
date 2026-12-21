/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_nlin - nonlinear system
 */

#include <dzco/dz_nlin.h>

/* initialize a nonlinear system. */
dzNLin *dzNLinInit(dzNLin *nlin)
{
  nlin->com = NULL;
  nlin->util = NULL;
  nlin->insize = nlin->outsize = 0;
  nlin->x = NULL;
  nlin->_input = nlin->_u = NULL;
  nlin->_xd = nlin->_f1 = nlin->_f2 = nlin->_h1 = nlin->_h2 = NULL;
  zODEInit( &nlin->_ode );
  return nlin;
}

/* the state equation passed to the integrator, which receives the input through the instance. */
static zVec _dzNLinStateDiffODE(double t, zVec x, void *util, zVec dx)
{
  dzNLin *nlin;

  nlin = (dzNLin *)util;
  return nlin->com->f( t, x, nlin->_input, nlin->util, dx );
}

/* allocate a nonlinear system. */
bool dzNLinAlloc(dzNLin *nlin, const dzNLinCom *com, void *util, int dim, int insize, int outsize)
{
  dzNLinInit( nlin );
  if( dim <= 0 || insize < 0 || outsize <= 0 ){
    ZRUNERROR( DZ_ERR_NLIN_INVALID_SIZE, dim, insize, outsize );
    return false;
  }
  if( !com || !com->f || !com->h ){
    ZRUNERROR( DZ_ERR_NLIN_NOFUNC );
    return false;
  }
  nlin->com = com;
  nlin->util = util;
  nlin->insize = insize;
  nlin->outsize = outsize;
  zODEAssign( &nlin->_ode, RKG, NULL, NULL ); /* Runge-Kutta-Gill's method */
  nlin->x = zVecAlloc( dim );
  nlin->_u = insize > 0 ? zVecAlloc( insize ) : NULL;
  nlin->_xd = zVecAlloc( dim );
  nlin->_f1 = zVecAlloc( dim );
  nlin->_f2 = zVecAlloc( dim );
  nlin->_h1 = zVecAlloc( outsize );
  nlin->_h2 = zVecAlloc( outsize );
  if( !nlin->x || ( insize > 0 && !nlin->_u ) || !nlin->_xd || !nlin->_f1 || !nlin->_f2 || !nlin->_h1 || !nlin->_h2 ||
      !zODECreate( &nlin->_ode, dim, 0, _dzNLinStateDiffODE ) ){
    dzNLinDestroy( nlin );
    return false;
  }
  return true;
}

/* destroy a nonlinear system. */
void dzNLinDestroy(dzNLin *nlin)
{
  zVecFreeAtOnce( 7, nlin->x, nlin->_u, nlin->_xd, nlin->_f1, nlin->_f2, nlin->_h1, nlin->_h2 );
  zODEDestroy( &nlin->_ode );
  dzNLinInit( nlin );
}

/* state equation of a nonlinear system. */
zVec dzNLinStateDiff(dzNLin *nlin, double t, const zVec x, const zVec u, zVec dx)
{
  return nlin->com->f( t, x, u, nlin->util, dx );
}

/* output equation of a nonlinear system. */
zVec dzNLinOutput(dzNLin *nlin, double t, const zVec x, const zVec u, zVec y)
{
  return nlin->com->h( t, x, u, nlin->util, y );
}

/* relative step of the central difference, which is about the cubic root of the machine epsilon. */
#define DZ_NLIN_DIFF_STEP 6.0e-6

/* Jacobian matrix of a function with respect to x by the central difference. */
static zMat _dzNLinJacobiNum(dzNLin *nlin, zVec (* func)(double,const zVec,const zVec,void*,zVec), double t, const zVec x, const zVec u, zVec v1, zVec v2, zMat jac)
{
  double h;
  int i, j;

  zVecCopyNC( x, nlin->_xd );
  for( j=0; j<zVecSizeNC(x); j++ ){
    h = DZ_NLIN_DIFF_STEP * zMax( 1, fabs( zVecElemNC(x,j) ) );
    zVecElemNC(nlin->_xd,j) = zVecElemNC(x,j) + h;
    func( t, nlin->_xd, u, nlin->util, v1 );
    zVecElemNC(nlin->_xd,j) = zVecElemNC(x,j) - h;
    func( t, nlin->_xd, u, nlin->util, v2 );
    zVecElemNC(nlin->_xd,j) = zVecElemNC(x,j);
    h = 0.5 / h;
    for( i=0; i<zVecSizeNC(v1); i++ )
      zMatSetElemNC( jac, i, j, ( zVecElemNC(v1,i) - zVecElemNC(v2,i) ) * h );
  }
  return jac;
}

/* Jacobian matrix of the state equation of a nonlinear system. */
zMat dzNLinStateJacobi(dzNLin *nlin, double t, const zVec x, const zVec u, zMat jac)
{
  return nlin->com->fx ? nlin->com->fx( t, x, u, nlin->util, jac ) :
    _dzNLinJacobiNum( nlin, nlin->com->f, t, x, u, nlin->_f1, nlin->_f2, jac );
}

/* Jacobian matrix of the output equation of a nonlinear system. */
zMat dzNLinOutputJacobi(dzNLin *nlin, double t, const zVec x, const zVec u, zMat jac)
{
  return nlin->com->hx ? nlin->com->hx( t, x, u, nlin->util, jac ) :
    _dzNLinJacobiNum( nlin, nlin->com->h, t, x, u, nlin->_h1, nlin->_h2, jac );
}

/* update the state of a nonlinear system. */
zVec dzNLinStateUpdate(dzNLin *nlin, double t, const zVec input, double dt)
{
  nlin->_input = input;
  zODEUpdate( &nlin->_ode, t, nlin->x, dt, nlin );
  nlin->_input = NULL;
  return nlin->x;
}
