/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_kf - Kalman filters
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
  .typestr = "KF",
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

/* extended Kalman filter */

static void _dzSysEKFDestroy(dzSys *sys)
{
  if( sys->prp )
    dzEKFDestroy( dzSysEKF(sys) );
  dzSysDefaultDestroy( sys );
}

static void _dzSysEKFRefresh(dzSys *sys)
{
  dzEKFReset( dzSysEKF(sys) );
  dzSysEKFTime(sys) = 0;
  zVecCopyNC( dzEKFState(dzSysEKF(sys)), dzSysOutput(sys) );
}

static zVec _dzSysEKFUpdate(dzSys *sys, double dt)
{
  dzEKF *ekf;
  int i, nu;

  ekf = dzSysEKF(sys);
  nu = dzEKFInputSize(ekf);
  for( i=0; i<nu; i++ )
    zVecSetElemNC( ekf->nlin._u, i, dzSysInputVal(sys,i) );
  for( i=0; i<dzEKFMeasSize(ekf); i++ )
    zVecSetElemNC( ekf->_y, i, dzSysInputVal(sys,nu+i) );
  dzEKFUpdate( ekf, dzSysEKFTime(sys), ekf->nlin._u, ekf->_y, dt );
  dzSysEKFTime(sys) += dt;
  return zVecCopyNC( dzEKFState(ekf), dzSysOutput(sys) );
}

/* an extended Kalman filter is not described in ZTK format. */
static dzSys *_dzSysEKFFromZTK(dzSys *sys, ZTK *ztk)
{
  ZRUNERROR( DZ_ERR_EKF_ZTK_UNSUPPORTED );
  return NULL;
}

/* nothing is printed in addition to the type and the name. */
static void _dzSysEKFFPrintZTK(FILE *fp, const dzSys *sys){}

dzSysCom dz_sys_ekf_com = {
  .typestr = "EKF",
  ._destroy = _dzSysEKFDestroy,
  ._refresh = _dzSysEKFRefresh,
  ._update = _dzSysEKFUpdate,
  ._fromZTK = _dzSysEKFFromZTK,
  ._fprintZTK = _dzSysEKFFPrintZTK,
};

/* allocate an extended Kalman filter as a system. */
dzSys *dzSysEKFAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int meassize)
{
  dzSysInit( sys );
  if( !( sys->prp = zAlloc( dzSysEKFPrp, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  sys->com = &dz_sys_ekf_com;
  dzEKFInit( dzSysEKF(sys) );
  dzSysEKFTime(sys) = 0;
  if( !dzEKFAlloc( dzSysEKF(sys), com, util, dim, insize, meassize ) ) goto FAILURE;
  dzSysAllocInput( sys, insize + meassize );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, dim ) ) goto FAILURE;
  zVecCopyNC( dzEKFState(dzSysEKF(sys)), dzSysOutput(sys) );
  return sys;

 FAILURE:
  dzSysDestroy( sys );
  return NULL;
}

/* unscented Kalman filter */

static void _dzSysUKFDestroy(dzSys *sys)
{
  if( sys->prp )
    dzUKFDestroy( dzSysUKF(sys) );
  dzSysDefaultDestroy( sys );
}

static void _dzSysUKFRefresh(dzSys *sys)
{
  dzUKFReset( dzSysUKF(sys) );
  dzSysUKFTime(sys) = 0;
  zVecCopyNC( dzUKFState(dzSysUKF(sys)), dzSysOutput(sys) );
}

static zVec _dzSysUKFUpdate(dzSys *sys, double dt)
{
  dzUKF *ukf;
  int i, nu;

  ukf = dzSysUKF(sys);
  nu = dzUKFInputSize(ukf);
  for( i=0; i<nu; i++ )
    zVecSetElemNC( ukf->nlin._u, i, dzSysInputVal(sys,i) );
  for( i=0; i<dzUKFMeasSize(ukf); i++ )
    zVecSetElemNC( ukf->_y, i, dzSysInputVal(sys,nu+i) );
  dzUKFUpdate( ukf, dzSysUKFTime(sys), ukf->nlin._u, ukf->_y, dt );
  dzSysUKFTime(sys) += dt;
  return zVecCopyNC( dzUKFState(ukf), dzSysOutput(sys) );
}

/* an unscented Kalman filter is not described in ZTK format. */
static dzSys *_dzSysUKFFromZTK(dzSys *sys, ZTK *ztk)
{
  ZRUNERROR( DZ_ERR_UKF_ZTK_UNSUPPORTED );
  return NULL;
}

/* nothing is printed in addition to the type and the name. */
static void _dzSysUKFFPrintZTK(FILE *fp, const dzSys *sys){}

dzSysCom dz_sys_ukf_com = {
  .typestr = "UKF",
  ._destroy = _dzSysUKFDestroy,
  ._refresh = _dzSysUKFRefresh,
  ._update = _dzSysUKFUpdate,
  ._fromZTK = _dzSysUKFFromZTK,
  ._fprintZTK = _dzSysUKFFPrintZTK,
};

/* allocate an unscented Kalman filter as a system. */
dzSys *dzSysUKFAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int meassize)
{
  dzSysInit( sys );
  if( !( sys->prp = zAlloc( dzSysUKFPrp, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  sys->com = &dz_sys_ukf_com;
  dzUKFInit( dzSysUKF(sys) );
  dzSysUKFTime(sys) = 0;
  if( !dzUKFAlloc( dzSysUKF(sys), com, util, dim, insize, meassize ) ) goto FAILURE;
  dzSysAllocInput( sys, insize + meassize );
  if( dzSysInputNum(sys) == 0 || !dzSysAllocOutput( sys, dim ) ) goto FAILURE;
  zVecCopyNC( dzUKFState(dzSysUKF(sys)), dzSysOutput(sys) );
  return sys;

 FAILURE:
  dzSysDestroy( sys );
  return NULL;
}
