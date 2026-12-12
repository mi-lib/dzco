/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_lin - linear system
 */

#include <dzco/dz_sys.h>

static void _dzSysLinDestroy(dzSys *sys)
{
  if( sys->prp )
    dzLinDestroy( dzSysLin(sys) );
  dzSysDefaultDestroy( sys );
}

static void _dzSysLinRefresh(dzSys *sys)
{
  if( dzLinDim( dzSysLin(sys) ) > 0 ) zVecZero( dzSysLin(sys)->x );
}

static zVec _dzSysLinUpdate(dzSys *sys, double dt)
{
  dzLin *lin;
  int i;

  lin = dzSysLin(sys);
  for( i=0; i<dzLinInputSize(lin); i++ )
    zVecSetElemNC( lin->_u, i, dzSysInputVal(sys,i) );
  dzLinStateUpdate( lin, lin->_u, dt );
  return dzLinOutput( lin, lin->_u, dzSysOutput(sys) );
}

static void _dzSysLinFPrintZTK(FILE *fp, const dzSys *sys)
{
  dzLinFPrintZTK( fp, dzSysLin(sys) );
}

static dzSys *_dzSysLinFromZTK(dzSys *sys, ZTK *ztk);

dzSysCom dz_sys_lin_com = {
  .typestr = "linear",
  ._destroy = _dzSysLinDestroy,
  ._refresh = _dzSysLinRefresh,
  ._update = _dzSysLinUpdate,
  ._fromZTK = _dzSysLinFromZTK,
  ._fprintZTK = _dzSysLinFPrintZTK,
};

/* allocate an empty instance of dzLin for a linear system. */
static dzSys *_dzSysLinAllocPrp(dzSys *sys)
{
  dzSysInit( sys );
  if( !( sys->prp = zAlloc( dzLin, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  dzLinInit( dzSysLin(sys) );
  sys->com = &dz_sys_lin_com;
  return sys;
}

/* allocate input ports and output vector of a linear system. */
static dzSys *_dzSysLinAllocIO(dzSys *sys, int insize, int outsize)
{
  dzSysAllocInput( sys, insize );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, outsize ) ){
    ZALLOCERROR();
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}

static dzSys *_dzSysLinFromZTK(dzSys *sys, ZTK *ztk)
{
  if( !_dzSysLinAllocPrp( sys ) ) return NULL;
  if( !dzLinFromZTK( dzSysLin(sys), ztk ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return _dzSysLinAllocIO( sys, dzLinInputSize(dzSysLin(sys)), dzLinOutputSize(dzSysLin(sys)) );
}

/* allocate a linear system. */
dzSys *dzSysLinAlloc(dzSys *sys, int dim, int insize, int outsize)
{
  if( insize <= 0 || outsize <= 0 ){
    dzSysInit( sys );
    ZRUNERROR( DZ_ERR_LIN_INVALID_IOSIZE, insize, outsize );
    return NULL;
  }
  if( !_dzSysLinAllocPrp( sys ) || !_dzSysLinAllocIO( sys, insize, outsize ) ) return NULL;
  if( dim >= 0 && !dzLinAlloc( dzSysLin(sys), dim, insize, outsize ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}
