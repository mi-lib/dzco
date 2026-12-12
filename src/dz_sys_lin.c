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
  dzLinStateUpdate( dzSysLin(sys), dzSysInputVal(sys,0), dt );
  dzSysOutputVal(sys,0) = dzLinOutput( dzSysLin(sys), dzSysInputVal(sys,0) );
  return dzSysOutput(sys);
}

static void _dzSysLinFPrintZTK(FILE *fp, const dzSys *sys)
{
  dzLinFPrintZTK( fp, dzSysLin(sys) );
}

static dzSys *_dzSysLinFromZTK(dzSys *sys, ZTK *ztk)
{
  if( !dzSysLinAlloc( sys, -1 ) ) return NULL;
  if( !dzLinFromZTK( dzSysLin(sys), ztk ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}

dzSysCom dz_sys_lin_com = {
  .typestr = "lin",
  ._destroy = _dzSysLinDestroy,
  ._refresh = _dzSysLinRefresh,
  ._update = _dzSysLinUpdate,
  ._fromZTK = _dzSysLinFromZTK,
  ._fprintZTK = _dzSysLinFPrintZTK,
};

/* allocate a linear system. */
dzSys *dzSysLinAlloc(dzSys *sys, int dim)
{
  dzSysInit( sys );
  dzSysAllocInput( sys, 1 );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, 1 ) ||
      !( sys->prp = zAlloc( dzLin, 1 ) ) ){
    ZALLOCERROR();
    dzSysDefaultDestroy( sys );
    return NULL;
  }
  dzLinInit( dzSysLin(sys) );
  sys->com = &dz_sys_lin_com;
  if( dim >= 0 && !dzLinAlloc( dzSysLin(sys), dim ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}
