/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys_tf - transfer function by polynomial rational expression
 */

#ifndef __DZ_SYS_TF_H__
#define __DZ_SYS_TF_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief allocate a transfer function by polynomial rational expression.
 *
 * dzSysTFAlloc() allocates a transfer function \a sys, which holds an instance of dzTF accessible by
 * dzSysTF(). If \a dsize is zero or positive, the instance is allocated by dzTFAlloc() with the
 * degrees of the numerator \a nsize and the denominator \a dsize, and the coefficients are to be set
 * through dzSysTF() afterward. If \a dsize is negative, the instance is left empty, and is to be
 * created through dzSysTF() afterward by any function that creates an instance of dzTF, e.g.,
 * dzTFCreateZeroPole() and dzTFFromZTK(), which must not be applied to an instance already allocated.
 * The instance is destroyed by dzSysDestroy().
 *
 * The output and the state are computed by dzTFOutput() and dzTFStateUpdate(), respectively, in the
 * same way with a linear system in the controllable canonical form. Whether the transfer function is
 * proper is not checked; see dzTFIsProper().
 * \return
 * dzSysTFAlloc() returns the null pointer if it fails to allocate internal memory. Otherwise, a
 * pointer \a sys is returned.
 */
__DZCO_EXPORT dzSys *dzSysTFAlloc(dzSys *sys, int nsize, int dsize);

#define dzSysTF(sys) ((dzTF *)((sys)->prp))

__DZCO_EXPORT dzSysCom dz_sys_tf_com;

__END_DECLS

#endif /* __DZ_SYS_TF_H__ */
