/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_lin - linear system
 */

#ifndef __DZ_SYS_LIN_H__
#define __DZ_SYS_LIN_H__

/* NOTE: never include this header file in user programs. */

#include <dzco/dz_lin.h>

__BEGIN_DECLS

/*! \brief allocate a linear system.
 *
 * dzSysLinAlloc() allocates a linear system \a sys with \a insize inputs and \a outsize outputs, which
 * holds an instance of dzLin accessible by dzSysLin(). \a insize and \a outsize have to be positive.
 * If \a dim is zero or positive, the instance is allocated by dzLinAlloc() with the dimension \a dim,
 * and the system matrices are to be set through dzSysLin() afterward. If \a dim is negative, the
 * instance is left empty, and is to be created through dzSysLin() afterward by any function that creates
 * an instance of dzLin, e.g., dzTF2LinCtrlCanon() and dzLinFromZTK(), which must not be applied to an
 * instance already allocated. The input and output sizes of the instance have to be \a insize and
 * \a outsize, respectively.
 * The instance is destroyed by dzSysDestroy().
 * \return
 * dzSysLinAlloc() returns the null pointer if \a insize or \a outsize is not positive, or it fails to
 * allocate internal memory. Otherwise, a pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysLinAlloc(dzSys *sys, int dim, int insize, int outsize);

#define dzSysLin(sys) ((dzLin *)((sys)->prp))

__DZCO_EXPORT dzSysCom dz_sys_lin_com;

__END_DECLS

#endif /* __DZ_SYS_LIN_H__ */
