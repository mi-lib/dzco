/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_tf - transfer function by polynomial rational expression
 */

#include <dzco/dz_sys.h>

static void _dzSysTFDestroy(dzSys *sys)
{
  if( sys->prp )
    dzTFDestroy( dzSysTF(sys) );
  dzSysDefaultDestroy( sys );
}

static void _dzSysTFRefresh(dzSys *sys)
{
  dzTFStateZero( dzSysTF(sys) );
}

static zVec _dzSysTFUpdate(dzSys *sys, double dt)
{
  dzTFStateUpdate( dzSysTF(sys), dzSysInputVal(sys,0), dt );
  dzSysOutputVal(sys,0) = dzTFOutput( dzSysTF(sys), dzSysInputVal(sys,0) );
  return dzSysOutput(sys);
}

static dzSys *_dzSysTFFromZTK(dzSys *sys, ZTK *ztk)
{
  if( !dzSysTFAlloc( sys, -1, -1 ) ) return NULL;
  if( !dzTFFromZTK( dzSysTF(sys), ztk ) || !dzTFIsProper( dzSysTF(sys) ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}

static void _dzSysTFFPrintZTK(FILE *fp, const dzSys *sys)
{
  dzTFFPrintZTK( fp, dzSysTF(sys) );
}

dzSysCom dz_sys_tf_com = {
  .typestr = "tf",
  ._destroy = _dzSysTFDestroy,
  ._refresh = _dzSysTFRefresh,
  ._update = _dzSysTFUpdate,
  ._fromZTK = _dzSysTFFromZTK,
  ._fprintZTK = _dzSysTFFPrintZTK,
};

/* allocate a transfer function by a polynomial rational expression. */
dzSys *dzSysTFAlloc(dzSys *sys, int nsize, int dsize)
{
  dzSysInit( sys );
  dzSysAllocInput( sys, 1 );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, 1 ) ||
      !( sys->prp = zAlloc( dzTF, 1 ) ) ){
    ZALLOCERROR();
    dzSysDefaultDestroy( sys );
    return NULL;
  }
  dzTFInit( dzSysTF(sys) );
  sys->com = &dz_sys_tf_com;
  if( dsize >= 0 && !dzTFAlloc( dzSysTF(sys), nsize, dsize ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return sys;
}
