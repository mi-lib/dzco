/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_kf - Kalman filter
 */

#include <dzco/dz_sys.h>

static void _dzSysKFDestroy(dzSys *sys)
{
  if( sys->prp )
    dzKFDestroy( dzSysKF(sys) );
  dzSysDefaultDestroy( sys );
}

static void _dzSysKFRefresh(dzSys *sys)
{
  dzKFReset( dzSysKF(sys) );
  zVecCopyNC( dzKFState(dzSysKF(sys)), dzSysOutput(sys) );
}

static zVec _dzSysKFUpdate(dzSys *sys, double dt)
{
  dzKF *kf;
  int i, nu;

  kf = dzSysKF(sys);
  nu = dzKFInputSize(kf);
  for( i=0; i<nu; i++ )
    zVecSetElemNC( dzKFLin(kf)->_u, i, dzSysInputVal(sys,i) );
  for( i=0; i<dzKFMeasSize(kf); i++ )
    zVecSetElemNC( kf->_y, i, dzSysInputVal(sys,nu+i) );
  dzKFUpdate( kf, dzKFLin(kf)->_u, kf->_y, dt );
  return zVecCopyNC( dzKFState(kf), dzSysOutput(sys) );
}

static void _dzSysKFFPrintZTK(FILE *fp, const dzSys *sys)
{
  dzKFFPrintZTK( fp, dzSysKF(sys) );
}

static dzSys *_dzSysKFFromZTK(dzSys *sys, ZTK *ztk);

dzSysCom dz_sys_kf_com = {
  .typestr = "kalmanfilter",
  ._destroy = _dzSysKFDestroy,
  ._refresh = _dzSysKFRefresh,
  ._update = _dzSysKFUpdate,
  ._fromZTK = _dzSysKFFromZTK,
  ._fprintZTK = _dzSysKFFPrintZTK,
};

/* allocate an empty instance of dzKF for a Kalman filter. */
static dzSys *_dzSysKFAllocPrp(dzSys *sys)
{
  dzSysInit( sys );
  if( !( sys->prp = zAlloc( dzKF, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  dzKFInit( dzSysKF(sys) );
  sys->com = &dz_sys_kf_com;
  return sys;
}

/* allocate input ports and output vector of a Kalman filter. */
static dzSys *_dzSysKFAllocIO(dzSys *sys)
{
  dzKF *kf;

  kf = dzSysKF(sys);
  dzSysAllocInput( sys, dzKFInputSize(kf) + dzKFMeasSize(kf) );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, dzKFDim(kf) ) ){
    ZALLOCERROR();
    dzSysDestroy( sys );
    return NULL;
  }
  zVecCopyNC( dzKFState(kf), dzSysOutput(sys) );
  return sys;
}

static dzSys *_dzSysKFFromZTK(dzSys *sys, ZTK *ztk)
{
  if( !_dzSysKFAllocPrp( sys ) ) return NULL;
  if( !dzKFFromZTK( dzSysKF(sys), ztk ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return _dzSysKFAllocIO( sys );
}

/* allocate a Kalman filter as a system. */
dzSys *dzSysKFAlloc(dzSys *sys, int dim, int insize, int meassize)
{
  if( !_dzSysKFAllocPrp( sys ) ) return NULL;
  if( !dzKFAlloc( dzSysKF(sys), dim, insize, meassize ) ){
    dzSysDestroy( sys );
    return NULL;
  }
  return _dzSysKFAllocIO( sys );
}
