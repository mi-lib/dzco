/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_nlin - nonlinear system
 */

#include <dzco/dz_sys.h>

static void _dzSysNLinDestroy(dzSys *sys)
{
  if( sys->prp ){
    dzNLinDestroy( dzSysNLin(sys) );
    zVecFree( dzSysNLinInitState(sys) );
  }
  dzSysDefaultDestroy( sys );
}

static void _dzSysNLinRefresh(dzSys *sys)
{
  zVecCopyNC( dzSysNLinInitState(sys), dzSysNLin(sys)->x );
  dzSysNLinTime(sys) = 0;
  zVecZero( dzSysOutput(sys) );
}

static zVec _dzSysNLinUpdate(dzSys *sys, double dt)
{
  dzNLin *nlin;
  int i;

  nlin = dzSysNLin(sys);
  for( i=0; i<dzNLinInputSize(nlin); i++ )
    zVecSetElemNC( nlin->_u, i, dzSysInputVal(sys,i) );
  dzNLinStateUpdate( nlin, dzSysNLinTime(sys), nlin->_u, dt );
  dzSysNLinTime(sys) += dt;
  return dzNLinOutput( nlin, dzSysNLinTime(sys), nlin->x, nlin->_u, dzSysOutput(sys) );
}

/* a nonlinear system is not described in ZTK format. */
static dzSys *_dzSysNLinFromZTK(dzSys *sys, ZTK *ztk)
{
  ZRUNERROR( DZ_ERR_NLIN_ZTK_UNSUPPORTED );
  return NULL;
}

/* nothing is printed in addition to the type and the name. */
static void _dzSysNLinFPrintZTK(FILE *fp, const dzSys *sys){}

dzSysCom dz_sys_nlin_com = {
  .typestr = "nonlinear",
  ._destroy = _dzSysNLinDestroy,
  ._refresh = _dzSysNLinRefresh,
  ._update = _dzSysNLinUpdate,
  ._fromZTK = _dzSysNLinFromZTK,
  ._fprintZTK = _dzSysNLinFPrintZTK,
};

/* allocate a nonlinear system. */
dzSys *dzSysNLinAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int outsize)
{
  dzSysInit( sys );
  if( !( sys->prp = zAlloc( dzSysNLinPrp, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  sys->com = &dz_sys_nlin_com;
  dzNLinInit( dzSysNLin(sys) );
  dzSysNLinTime(sys) = 0;
  if( !dzNLinAlloc( dzSysNLin(sys), com, util, dim, insize, outsize ) ||
      !( dzSysNLinInitState(sys) = zVecAlloc( dim ) ) ) goto FAILURE;
  if( insize > 0 ){
    dzSysAllocInput( sys, insize );
    if( dzSysInputNum(sys) == 0 ) goto FAILURE;
  }
  if( !dzSysAllocOutput( sys, outsize ) ) goto FAILURE;
  return sys;

 FAILURE:
  dzSysDestroy( sys );
  return NULL;
}
