/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_lin - linear system
 */

#ifndef __DZ_LIN_H__
#define __DZ_LIN_H__

#include <dzco/dz_tf.h>

/*! \struct dzLin
 * \brief general linear system.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzLin ){
  zMat a;    /*!< A matrix */
  zVec b;    /*!< B matrix */
  zVec c;    /*!< C matrix */
  zVec x;    /*!< state variable vector */
  double d;  /*!< direct transmission coefficient */
  /*! \cond */
  zVec _ax;  /* inner working memory space */
  zVec _bu;  /* inner working memory space */
  zODE _ode; /* integrator */
  /*! \endcond */
};

__BEGIN_DECLS

#define dzLinDim(c) ( (c)->x ? zVecSizeNC((c)->x) : 0 )

/*! \brief initialize a linear system.
 */
__DZCO_EXPORT dzLin *dzLinInit(dzLin *lin);

/*! \brief allocate and destroy work space for general linear system.
 *
 * dzLinAlloc() creates a general linear system \a c desecribed
 * as
 *   dx = A x + b u    (state equation)
 *    y = c x + d u    (output equation)
 * \a dim is a dimention of the system. If \a dim is zero, the system is a static gain y = d u, which has
 * no state, and A, b and c are not allocated. Functions to analyze or design a system, e.g.,
 * dzLinIsCtrl(), dzLinPoleAssign() and dzLinLQR(), fail for such a system.
 *
 * dzLinDestroy() destroys the internal work space of \a c, and initializes \a c.
 * \return
 * dzLinAlloc() returns the true value if succeeding to create
 * the instance, or the false value otherwise.
 *
 * dzLinDestroy() returns no value.
 */
__DZCO_EXPORT bool dzLinAlloc(dzLin *c, int dim);
__DZCO_EXPORT void dzLinDestroy(dzLin *c);

/*! \brief check if two linear systems are equal. */
__DZCO_EXPORT bool dzLinEqual(const dzLin *lin1, const dzLin *lin2);

/*! \brief output and update the inner state of linear system.
 *
 * dzLinStateUpdate() updates the inner state of linear system
 * \a c. \a input is the input to \a c.
 *
 * dzLinObsUpdate() updates the inner state of linear system
 * \a c which functions as an observer.
 * \a k is an observer gain, \a input is the input to \a c,
 * and \a error is an error between the predicted and the real
 * output of the plant (the former minus the latter is \a error).
 *
 * dzLinOutput() computes the output value of \a c by the
 * current state and the input \a input.
 * \return
 * dzLinStateUpdate() and dzLinObsUpdate() returns no value.
 *
 * dzLinOutput() returns the value calculated.
 * \notes
 * dzLin function family does never check if the given system
 * is really a linear system. When a system created by other
 * function than dzLinAlloc() is given, anything might happen.
 * \sa
 * dzLinCreateObs, dzLinStateFeedback
 */
__DZCO_EXPORT void dzLinStateUpdate(dzLin *c, double input, double dt);
__DZCO_EXPORT void dzLinObsUpdate(dzLin *c, zVec k, double input, double error, double dt);
__DZCO_EXPORT double dzLinOutput(dzLin *c, double input);

/*! \brief state feedback for linear system.
 *
 * dzLinStateFeedback() reinputs a state-feedback value, namely,
 * u = -\a f ( x - \a ref ), where \a f is a feedback gain and
 * \a ref is the reference.
 * \return
 * dzLinStateFeedback() returns the computed input value.
 * \notes
 * When the input of \a c is not detected, nothing happens.
 * \sa
 * dzLinPoleAssign, dzLinCreateObs, dzLinLQR
 */
__DZCO_EXPORT double dzLinStateFeedback(dzLin *c, zVec ref, zVec f);

/*! \brief check if a state feedback stabilizes a linear system.
 *
 * dzLinStateFeedbackIsStable() checks if the state feedback u = -\a f x stabilizes a linear system
 * \a c, namely, if all the eigenvalues of the closed-loop matrix A - b \a f^T have negative real
 * parts, where A and b are the state transition matrix and the input coefficient vector of \a c,
 * respectively.
 * \return
 * dzLinStateFeedbackIsStable() returns the true value if the closed-loop system is stable.
 * Otherwise, the false value is returned. It also returns the false value if the size of \a f is
 * different from that of b, it fails to allocate working memory, or the eigenvalues are not found.
 * \sa
 * dzLinStateFeedback, dzLinPoleAssign, dzLinLQR
 */
__DZCO_EXPORT bool dzLinStateFeedbackIsStable(const dzLin *c, const zVec f);

/*! \brief create controllability / observability matrix.
 *
 * dzLinCtrlMat() and dzLinObsMat() make the given matrix \a m
 * to be the controllability / observability matrix of a linear
 * system \a c, respectively.
 * \return
 * dzLinCtrlMat() and dzLinObsMat() return a pointer \a m.
 */
__DZCO_EXPORT zMat dzLinCtrlMat(dzLin *c, zMat m);
__DZCO_EXPORT zMat dzLinObsMat(dzLin *c, zMat m);

/*! \brief values to check if the linear system is controllable / observable.
 */
__DZCO_EXPORT double dzLinCtrlDet(dzLin *c);
__DZCO_EXPORT double dzLinObsDet(dzLin *c);

/*! \brief check if the linear system is controllable / observable.
 *
 * dzLinIsCtrl() checks if the linear system \a c is controllable.
 *
 * dzLinIsObs() checks if the linear system \a c is observable.
 * \return
 * dzLinIsCtrl() returns the true value if \a c is controllable.
 *
 * dzLinIsObs() returns the true value if \a c is observable.
 */
__DZCO_EXPORT bool dzLinIsCtrl(dzLin *c);
__DZCO_EXPORT bool dzLinIsObs(dzLin *c);

/*! \brief pole assignment of linear system control.
 *
 * dzLinCtrlCanon() calculates the "inverse" of a matrix which
 * transforms the given linear system \a c into a controllable
 * canonical form.
 *
 * Suppose the system is expressed as follows.
 *   dx/dt = A x + b u
 *       y = c x + d u
 * Then, it will be tranformed into a controllable
 * canonical form by \a t as follows.
 *   dz/dt = \a t A \a t^-1 z + \a t b u
 *       y = c \a t^-1 z + d u
 *
 * dzLinPoleAssign() calculates a state feedback gain vector
 * \a f which assigns the poles of resultant autonomous system
 * for \a c to the given \a pole.
 *
 * dzLinCreateObs() creates an observer of the given linear
 * system \a c so as to locate the eigenvalues at \a pole. The
 * observer gains calculated is put into \a f. The implementation
 * of it is in accordance with duality, and utilizes dzLinPoleAssign().
 * \return
 * dzLinCtrlCanon() returns a pointer to \a t, if succeeding.
 * Otherwise, the null pointer is returned.
 *
 * dzLinPoleAssign() returns a pointer \a f, if succeeding.
 * Otherwise, the null pointer is returned.
 *
 * dzLinCreateObs() returns a pointer \a f, if succeeding.
 * Otherwise, the null pointer is returned.
 * \notes
 * Note that dzLinCtrlCanon() calculates "the inverse" of a
 * transformation matrix for convenience of implementation.
 * \sa
 * dzLinStateFeedback, dzLinObsUpdate
 */
__DZCO_EXPORT zMat dzLinCtrlCanon(dzLin *c, zMat t);
__DZCO_EXPORT zVec dzLinPoleAssign(dzLin *c, zVec pole, zVec f);
__DZCO_EXPORT zVec dzLinCreateObs(dzLin *c, zVec pole, zVec k);

/*! \brief algebraic Riccati equation solver of linear system.
 *
 * dzLinRiccatiSolve() finds the stabilizing solution P of the algebraic Riccati equation
 *  Q + P A + A^T P - P b b^T P / r = 0
 * for the linear-quadratic optimal regulator of a linear system \a c, where A and b are the state
 * transition matrix and the input coefficient vector of \a c, respectively. \a q is the weighting
 * matrix Q to the state vector, which has to be symmetric and positive-semidefinite, and \a r is the
 * weighting value to the input, which has to be positive. The solution is stored in \a p.
 * The equation is solved by zRiccatiSolve().
 * \return
 * dzLinRiccatiSolve() returns a pointer \a p if it succeeds. Otherwise, the null pointer is returned.
 * \sa
 * dzLinLQR, zRiccatiSolve
 */
__DZCO_EXPORT zMat dzLinRiccatiSolve(const dzLin *c, const zMat q, double r, zMat p);

/*! \brief linear optimal regulator of linear system control.
 *
 * dzLinLQR() creates the linear-quadratic optimal regulator
 * of \a c. \a q is the weighting vector to the state vector,
 * where all components should be more than or equal to zero.
 * \a r, which must be positive, is the weighting value to
 * the input.
 * \return
 * dzLinLQR() returns a pointer \a f, if succeeding.
 * Otherwise, the null pointer is returned.
 * \sa
 * dzLinStateFeedback, dzLinRiccatiSolve
 */
__DZCO_EXPORT zVec dzLinLQR(dzLin *c, zVec q, double r, zVec f);

/*! \brief conversion from polynomial transfer function to linear system.
 *
 * dzTF2LinCtrlCanon() converts the given polynomial transfer
 * function \a tf to an equivalent linear state equation and
 * output equation in controllable canonical form. The result
 * is put into \a lin.
 *
 * dzTF2LinObsCanon() converts the given polynomial transfer
 * function \a tf to an equivalent linear state equation and
 * output equation in observable canonical form. The result
 * is put into \a lin.
 * \return
 * dzTF2LinCtrlCanon() and dzTF2LinObsCanon() return a
 * pointer \a lin.
 * If the equivalent expression does not exist, they return
 * the null pointer.
 */
__DZCO_EXPORT dzLin *dzTF2LinCtrlCanon(dzTF *tf, dzLin *lin);
__DZCO_EXPORT dzLin *dzTF2LinObsCanon(dzTF *tf, dzLin *lin);

/* ZTK */

#define ZTK_KEY_DZCO_LIN_A "a"
#define ZTK_KEY_DZCO_LIN_B "b"
#define ZTK_KEY_DZCO_LIN_C "c"
#define ZTK_KEY_DZCO_LIN_D "d"

__DZCO_EXPORT dzLin *dzLinFromZTK(dzLin *lin, ZTK *ztk);
__DZCO_EXPORT void dzLinFPrintZTK(FILE *fp, const dzLin *lin);

__END_DECLS

#endif /* __DZ_LIN_H__ */
