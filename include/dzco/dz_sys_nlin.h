/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_nlin - nonlinear system
 */

#ifndef __DZ_SYS_NLIN_H__
#define __DZ_SYS_NLIN_H__

/* NOTE: never include this header file in user programs. */

#include <dzco/dz_nlin.h>

/*! \struct dzSysNLinPrp
 * \brief properties of a nonlinear system as a system, which are accessed through the macros below.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzSysNLinPrp ){
  dzNLin nlin; /*!< nonlinear system */
  zVec x0;     /*!< initial state */
  double t;    /*!< elapsed time */
};

__BEGIN_DECLS

/*! \brief allocate a nonlinear system.
 *
 * dzSysNLinAlloc() allocates a nonlinear system \a sys with \a insize inputs and \a outsize outputs,
 * which holds an instance of dzNLin accessible by dzSysNLin(). \a com, \a util, \a dim, \a insize and
 * \a outsize are passed to dzNLinAlloc().
 * dzSysNLinInitState() is the initial state, initialized to be the zero vector, and dzSysNLinTime() is
 * the elapsed time. dzSysUpdate() updates the state from the elapsed time, advances the elapsed time,
 * and computes the output at the updated state. dzSysRefresh() sets the state for the initial state and
 * the elapsed time for zero, and zeroes the output.
 * A nonlinear system cannot be described in ZTK format, so that dzSysFromZTK() does not accept it.
 * The instance is destroyed by dzSysDestroy(). \a com and \a util are not freed.
 * \return
 * dzSysNLinAlloc() returns the null pointer if it fails to allocate the nonlinear system. Otherwise, a
 * pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysNLinAlloc(dzSys *sys, const dzNLinCom *com, void *util, int dim, int insize, int outsize);

#define dzSysNLin(sys)          ( &((dzSysNLinPrp *)((sys)->prp))->nlin )
#define dzSysNLinInitState(sys) ( ((dzSysNLinPrp *)((sys)->prp))->x0 )
#define dzSysNLinTime(sys)      ( ((dzSysNLinPrp *)((sys)->prp))->t )

__DZCO_EXPORT dzSysCom dz_sys_nlin_com;

__END_DECLS

#endif /* __DZ_SYS_NLIN_H__ */
