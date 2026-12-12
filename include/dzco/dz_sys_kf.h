/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_kf - Kalman filter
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

__END_DECLS

#endif /* __DZ_SYS_KF_H__ */
