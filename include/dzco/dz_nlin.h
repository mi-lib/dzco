/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_nlin - nonlinear system
 */

#ifndef __DZ_NLIN_H__
#define __DZ_NLIN_H__

#include <dzco/dz_lin.h>

/*! \struct dzNLinCom
 * \brief methods of a nonlinear system.
 *
 * A nonlinear system is described as
 *   dx = f(t,x,u)    (state equation)
 *    y = h(t,x,u)    (output equation)
 * where t is the time, x is the state (n), u is the input (m) and y is the output (p).
 *
 * f() puts f(t,\a x,\a u) into \a dx, and h() puts h(t,\a x,\a u) into \a y. fx() and hx() put the Jacobian
 * matrices of f and h with respect to x (n x n and p x n, respectively) into \a jac. All of them return
 * the pointer to the result. \a util is the pointer to an arbitrary data assigned by users, e.g., the
 * parameters of the system. \a u is the null pointer if the system has no input.
 * f() and h() have to be given, while fx() and hx() can be the null pointers, for which the Jacobian
 * matrices are computed numerically by the central difference.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzNLinCom ){
  zVec (* f)(double t, const zVec x, const zVec u, void *util, zVec dx);
  zVec (* h)(double t, const zVec x, const zVec u, void *util, zVec y);
  zMat (* fx)(double t, const zVec x, const zVec u, void *util, zMat jac);
  zMat (* hx)(double t, const zVec x, const zVec u, void *util, zMat jac);
};

/*! \struct dzNLin
 * \brief general nonlinear system with multiple inputs and outputs.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzNLin ){
  const dzNLinCom *com; /*!< methods */
  void *util;           /*!< data assigned by users, passed to the methods */
  int insize;           /*!< size of the input vector */
  int outsize;          /*!< size of the output vector */
  zVec x;               /*!< state variable vector */
  /*! \cond */
  zVec _input;          /* pointer to the input vector held during an update */
  zVec _u;              /* temporary space for the input vector, which is not for users */
  zVec _xd;             /* inner working memory space */
  zVec _f1, _f2;        /* inner working memory space */
  zVec _h1, _h2;        /* inner working memory space */
  zODE _ode;            /* integrator */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief dimension, input size and output size of a nonlinear system.
 *
 * dzNLinDim(), dzNLinInputSize() and dzNLinOutputSize() are the dimension n of the state, the size m of
 * the input vector and the size p of the output vector of a nonlinear system, respectively.
 */
#define dzNLinDim(nlin)        ( (nlin)->x ? zVecSizeNC((nlin)->x) : 0 )
#define dzNLinInputSize(nlin)  (nlin)->insize
#define dzNLinOutputSize(nlin) (nlin)->outsize

/*! \brief initialize a nonlinear system.
 */
__DZCO_EXPORT dzNLin *dzNLinInit(dzNLin *nlin);

/*! \brief allocate and destroy a nonlinear system.
 *
 * dzNLinAlloc() creates a nonlinear system \a nlin with the methods \a com and the data \a util assigned
 * by users (see dzNLinCom). \a dim is the dimension n of the state, \a insize is the size m of the input,
 * and \a outsize is the size p of the output. \a dim and \a outsize have to be positive, and \a insize
 * has to be zero or positive. f() and h() of \a com have to be given. The state is initialized to be the
 * zero vector.
 *
 * dzNLinDestroy() destroys the internal work space of \a nlin, and initializes \a nlin. \a com and
 * \a util are not freed.
 * \return
 * dzNLinAlloc() returns the true value if it succeeds. If any size is invalid, f() or h() is not given,
 * or it fails to allocate internal memory, the false value is returned.
 *
 * dzNLinDestroy() returns no value.
 */
__DZCO_EXPORT bool dzNLinAlloc(dzNLin *nlin, const dzNLinCom *com, void *util, int dim, int insize, int outsize);
__DZCO_EXPORT void dzNLinDestroy(dzNLin *nlin);

/*! \brief state equation, output equation and their Jacobian matrices of a nonlinear system.
 *
 * dzNLinStateDiff() computes f(\a t,\a x,\a u) of a nonlinear system \a nlin, and puts it into \a dx.
 *
 * dzNLinOutput() computes h(\a t,\a x,\a u) of \a nlin, and puts it into \a y.
 *
 * dzNLinStateJacobi() and dzNLinOutputJacobi() compute the Jacobian matrices of f and h with respect to
 * x at (\a t,\a x,\a u), respectively, and put them into \a jac. If the method to compute it is not given,
 * the Jacobian matrix is computed numerically by the central difference.
 *
 * \a x is not necessarily the state of \a nlin; the state of \a nlin is given as \a nlin->x. \a u has to
 * be the null pointer if \a nlin has no input. The sizes of the vectors and the matrices are not checked.
 * \return
 * dzNLinStateDiff() returns a pointer \a dx. dzNLinOutput() returns a pointer \a y.
 * dzNLinStateJacobi() and dzNLinOutputJacobi() return a pointer \a jac.
 */
__DZCO_EXPORT zVec dzNLinStateDiff(dzNLin *nlin, double t, const zVec x, const zVec u, zVec dx);
__DZCO_EXPORT zVec dzNLinOutput(dzNLin *nlin, double t, const zVec x, const zVec u, zVec y);
__DZCO_EXPORT zMat dzNLinStateJacobi(dzNLin *nlin, double t, const zVec x, const zVec u, zMat jac);
__DZCO_EXPORT zMat dzNLinOutputJacobi(dzNLin *nlin, double t, const zVec x, const zVec u, zMat jac);

/*! \brief update the state of a nonlinear system.
 *
 * dzNLinStateUpdate() updates the state \a nlin->x of a nonlinear system \a nlin from the time \a t for
 * a time step \a dt by Runge-Kutta-Gill's method, where the input \a input is held during the step.
 * \a input has to be the null pointer if \a nlin has no input.
 * An instance of dzNLin cannot be updated in more than one thread at a time.
 * \return
 * dzNLinStateUpdate() returns a pointer to the state.
 */
__DZCO_EXPORT zVec dzNLinStateUpdate(dzNLin *nlin, double t, const zVec input, double dt);

__END_DECLS

#endif /* __DZ_NLIN_H__ */
