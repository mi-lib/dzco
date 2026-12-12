/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_kf - Kalman filters
 */

#ifndef __DZ_SYS_KF_H__
#define __DZ_SYS_KF_H__

/* NOTE: never include this header file in user programs. */

#include <dzco/dz_kf.h>

__BEGIN_DECLS

/*! \brief allocate a Kalman filter as a system.
 *
 * dzSysKFAlloc() allocates a Kalman filter \a sys of a linear system with the dimension of the state
 * \a dim, the input size \a insize and the measurement size \a meassize by dzKFAlloc(). The instance of
 * dzKF is accessible by dzSysKF(), through which the system matrices and the covariances are to be set.
 * \a sys has \a insize + \a meassize inputs, the first \a insize of which are the input to the system,
 * and the rest of which are the measurement. It has \a dim outputs, which are the state estimate.
 * Every time it is updated by dzSysUpdate(), the estimate is predicted after the time step, and then,
 * corrected with the measurement by dzKFUpdate(). dzSysRefresh() resets the estimate by dzKFReset().
 * The instance is destroyed by dzSysDestroy().
 * \return
 * dzSysKFAlloc() returns the null pointer if it fails. Otherwise, a pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysKFAlloc(dzSys *sys, int dim, int insize, int meassize);

#define dzSysKF(sys) ((dzKF *)((sys)->prp))

__DZCO_EXPORT dzSysCom dz_sys_kf_com;

/*! \struct dzSysEKFPrp
 * \brief properties of an extended Kalman filter as a system, which are accessed through the macros below.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzSysEKFPrp ){
  dzEKF ekf; /*!< extended Kalman filter */
  double t;  /*!< elapsed time */
};

/*! \brief allocate an extended Kalman filter as a system.
 *
 * dzSysEKFAlloc() allocates an extended Kalman filter \a sys of a nonlinear system by dzEKFAlloc(), to
 * which \a com, \a util, \a dim, \a insize and \a meassize are passed. The instance of dzEKF is
 * accessible by dzSysEKF(), through which the covariances are to be set, and dzSysEKFTime() is the
 * elapsed time.
 * \a sys has \a insize + \a meassize inputs, the first \a insize of which are the input to the system,
 * and the rest of which are the measurement. It has \a dim outputs, which are the state estimate.
 * Every time it is updated by dzSysUpdate(), the estimate is predicted from the elapsed time after the
 * time step, and then, corrected with the measurement by dzEKFUpdate(), and the elapsed time is
 * advanced. dzSysRefresh() resets the estimate by dzEKFReset(), and sets the elapsed time for zero.
 * An extended Kalman filter cannot be described in ZTK format, so that dzSysFromZTK() does not accept
 * it. The instance is destroyed by dzSysDestroy(). \a com and \a util are not freed.
 * \return
 * dzSysEKFAlloc() returns the null pointer if it fails. Otherwise, a pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysEKFAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int meassize);

#define dzSysEKF(sys)     ( &((dzSysEKFPrp *)((sys)->prp))->ekf )
#define dzSysEKFTime(sys) ( ((dzSysEKFPrp *)((sys)->prp))->t )

__DZCO_EXPORT dzSysCom dz_sys_ekf_com;

/*! \struct dzSysUKFPrp
 * \brief properties of an unscented Kalman filter as a system, which are accessed through the macros below.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzSysUKFPrp ){
  dzUKF ukf; /*!< unscented Kalman filter */
  double t;  /*!< elapsed time */
};

/*! \brief allocate an unscented Kalman filter as a system.
 *
 * dzSysUKFAlloc() allocates an unscented Kalman filter \a sys of a nonlinear system by dzUKFAlloc(), to
 * which \a com, \a util, \a dim, \a insize and \a meassize are passed. The instance of dzUKF is
 * accessible by dzSysUKF(), through which the covariances and the parameters are to be set, and
 * dzSysUKFTime() is the elapsed time.
 * \a sys has \a insize + \a meassize inputs, the first \a insize of which are the input to the system,
 * and the rest of which are the measurement. It has \a dim outputs, which are the state estimate.
 * Every time it is updated by dzSysUpdate(), the estimate is predicted from the elapsed time after the
 * time step, and then, corrected with the measurement by dzUKFUpdate(), and the elapsed time is
 * advanced. dzSysRefresh() resets the estimate by dzUKFReset(), and sets the elapsed time for zero.
 * An unscented Kalman filter cannot be described in ZTK format, so that dzSysFromZTK() does not accept
 * it. The instance is destroyed by dzSysDestroy(). \a com and \a util are not freed.
 * \return
 * dzSysUKFAlloc() returns the null pointer if it fails. Otherwise, a pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysUKFAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int meassize);

#define dzSysUKF(sys)     ( &((dzSysUKFPrp *)((sys)->prp))->ukf )
#define dzSysUKFTime(sys) ( ((dzSysUKFPrp *)((sys)->prp))->t )

__DZCO_EXPORT dzSysCom dz_sys_ukf_com;

__END_DECLS

#endif /* __DZ_SYS_KF_H__ */
