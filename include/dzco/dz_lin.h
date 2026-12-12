/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_lin - linear system
 */

#ifndef __DZ_LIN_H__
#define __DZ_LIN_H__

#include <dzco/dz_tf.h>

/*! \struct dzLin
 * \brief general linear system with multiple inputs and outputs.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzLin ){
  zMat a;    /*!< state transition matrix A (n x n) */
  zMat b;    /*!< input coefficient matrix B (n x m) */
  zMat c;    /*!< output coefficient matrix C (p x n) */
  zMat d;    /*!< direct transmission matrix D (p x m) */
  zVec x;    /*!< state variable vector (n) */
  /*! \cond */
  zVec _ax;  /* inner working memory space */
  zVec _bu;  /* inner working memory space */
  zVec _u;   /* temporary space for the input vector, which is not for users */
  zODE _ode; /* integrator */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief dimension, input size and output size of a linear system.
 *
 * dzLinDim(), dzLinInputSize() and dzLinOutputSize() are the dimension n of the state, the size m of the
 * input vector and the size p of the output vector of a linear system, respectively.
 */
#define dzLinDim(c)        ( (c)->x ? zVecSizeNC((c)->x) : 0 )
#define dzLinInputSize(c)  ( (c)->d ? zMatColSizeNC((c)->d) : 0 )
#define dzLinOutputSize(c) ( (c)->d ? zMatRowSizeNC((c)->d) : 0 )

/*! \brief initialize a linear system.
 */
__DZCO_EXPORT dzLin *dzLinInit(dzLin *lin);

/*! \brief allocate and destroy work space for general linear system.
 *
 * dzLinAlloc() creates a general linear system \a c desecribed as
 *   dx = A x + B u    (state equation)
 *    y = C x + D u    (output equation)
 * \a dim is the dimension n of the state x, \a insize is the size m of the input u, and \a outsize is the
 * size p of the output y. The sizes of A, B, C and D are n x n, n x m, p x n and p x m, respectively, all
 * of which are initialized to be zero matrices. \a insize and \a outsize have to be positive.
 * If \a dim is zero, the system is a static gain y = D u, which has no state, and A, B and C are not
 * allocated. Functions to analyze or design a system, e.g., dzLinIsCtrl(), dzLinPoleAssign() and
 * dzLinLQR(), fail for such a system.
 *
 * dzLinDestroy() destroys the internal work space of \a c, and initializes \a c.
 * \return
 * dzLinAlloc() returns the true value if succeeding to create
 * the instance, or the false value otherwise.
 *
 * dzLinDestroy() returns no value.
 */
__DZCO_EXPORT bool dzLinAlloc(dzLin *c, int dim, int insize, int outsize);
__DZCO_EXPORT void dzLinDestroy(dzLin *c);

/*! \brief check if two linear systems are equal. */
__DZCO_EXPORT bool dzLinEqual(const dzLin *lin1, const dzLin *lin2);

/*! \brief output and update the inner state of linear system.
 *
 * dzLinStateUpdate() updates the inner state of linear system \a c for a time step \a dt, where the
 * input \a input to \a c is held during the step.
 *
 * dzLinObsUpdate() updates the inner state of linear system \a c which functions as an observer, namely,
 *   dx = A x + B \a input - \a k \a error,
 * where \a k is an observer gain matrix (n x p), and \a error is the error between the predicted and the
 * real outputs of the plant (the former minus the latter).
 *
 * dzLinOutput() computes the output of \a c from the current state and the input \a input, and puts it
 * into \a output.
 * \return
 * dzLinStateUpdate() and dzLinObsUpdate() returns no value.
 *
 * dzLinOutput() returns a pointer \a output.
 * \notes
 * These functions do not check the sizes of the given vectors and matrices.
 * \sa
 * dzLinCreateObs, dzLinStateFeedback
 */
__DZCO_EXPORT void dzLinStateUpdate(dzLin *c, const zVec input, double dt);
__DZCO_EXPORT void dzLinObsUpdate(dzLin *c, const zMat k, const zVec input, const zVec error, double dt);
__DZCO_EXPORT zVec dzLinOutput(const dzLin *c, const zVec input, zVec output);

/*! \brief state feedback for linear system.
 *
 * dzLinStateFeedback() computes a state-feedback input u = -\a f ( x - \a ref ), where \a f is a
 * feedback gain matrix (m x n) and \a ref is the reference of the state. If \a ref is the null pointer,
 * it is regarded as zero. The result is put into \a input. For a zero-dimensional linear system,
 * \a input is set for zero.
 * \return
 * dzLinStateFeedback() returns a pointer \a input.
 * \notes
 * dzLinStateFeedback() does not check the sizes of the given vectors and matrix.
 * \sa
 * dzLinPoleAssign, dzLinCreateObs, dzLinLQR
 */
__DZCO_EXPORT zVec dzLinStateFeedback(const dzLin *c, const zVec ref, const zMat f, zVec input);

/*! \brief check if a state feedback stabilizes a linear system.
 *
 * dzLinStateFeedbackIsStable() checks if the state feedback u = -\a f x stabilizes a linear system
 * \a c, namely, if all the eigenvalues of the closed-loop matrix A - B \a f have negative real
 * parts, where A and B are the state transition matrix and the input coefficient matrix of \a c,
 * respectively.
 * \return
 * dzLinStateFeedbackIsStable() returns the true value if the closed-loop system is stable.
 * Otherwise, the false value is returned. It also returns the false value if the size of \a f is not
 * m x n, it fails to allocate working memory, or the eigenvalues are not found.
 * \sa
 * dzLinStateFeedback, dzLinPoleAssign, dzLinLQR
 */
__DZCO_EXPORT bool dzLinStateFeedbackIsStable(const dzLin *c, const zMat f);

/*! \brief create controllability / observability matrix.
 *
 * dzLinCtrlMat() makes the given matrix \a m (n x nm) to be the controllability matrix
 * [ B A B ... A^(n-1) B ] of a linear system \a c.
 *
 * dzLinObsMat() makes the given matrix \a m (np x n) to be the observability matrix
 * [ C; C A; ... ; C A^(n-1) ] of a linear system \a c.
 * \return
 * dzLinCtrlMat() and dzLinObsMat() return a pointer \a m. If the size of \a m is wrong, or \a c is
 * zero-dimensional, they return the null pointer.
 */
__DZCO_EXPORT zMat dzLinCtrlMat(const dzLin *c, zMat m);
__DZCO_EXPORT zMat dzLinObsMat(const dzLin *c, zMat m);

/*! \brief values to check if a single-input / single-output linear system is controllable / observable.
 *
 * dzLinCtrlDet() and dzLinObsDet() compute the determinants of the controllability and observability
 * matrices of a linear system \a c normalized by the maximum absolute value of the components,
 * respectively. dzLinCtrlDet() accepts only a single-input system, and dzLinObsDet() accepts only a
 * single-output system.
 * \return
 * dzLinCtrlDet() and dzLinObsDet() return the values computed. They return zero if \a c is not a
 * single-input (single-output) system, or zero-dimensional.
 */
__DZCO_EXPORT double dzLinCtrlDet(const dzLin *c);
__DZCO_EXPORT double dzLinObsDet(const dzLin *c);

/*! \brief check if the linear system is controllable / observable.
 *
 * dzLinIsCtrl() checks if the linear system \a c is controllable, namely, if the controllability matrix
 * has full rank n.
 *
 * dzLinIsObs() checks if the linear system \a c is observable, namely, if the observability matrix
 * has full rank n.
 *
 * The ranks are found by the LQ decomposition with row pivoting zMatDecompLQ(), where a row is regarded as
 * linearly dependent on the preceding ones if the norm of its residual is not greater than zTOL times the
 * maximum norm of the rows.
 * \return
 * dzLinIsCtrl() returns the true value if \a c is controllable.
 *
 * dzLinIsObs() returns the true value if \a c is observable.
 */
__DZCO_EXPORT bool dzLinIsCtrl(const dzLin *c);
__DZCO_EXPORT bool dzLinIsObs(const dzLin *c);

/*! \brief pole assignment of single-input / single-output linear system control.
 *
 * dzLinCtrlCanon() calculates the "inverse" of a matrix which transforms a single-input linear system
 * \a c into a controllable canonical form.
 *
 * Suppose the system is expressed as follows.
 *   dx/dt = A x + b u
 *       y = C x + D u
 * Then, it will be tranformed into a controllable canonical form by \a t as follows.
 *   dz/dt = \a t A \a t^-1 z + \a t b u
 *       y = C \a t^-1 z + D u
 *
 * dzLinPoleAssign() calculates a state feedback gain matrix \a f (1 x n) of a single-input linear system
 * \a c which assigns the poles of resultant autonomous system to the given \a pole.
 *
 * dzLinCreateObs() creates an observer of a single-output linear system \a c so as to locate the
 * eigenvalues at \a pole. The observer gain matrix (n x 1) calculated is put into \a k. The
 * implementation of it is in accordance with duality, and utilizes dzLinPoleAssign().
 * \return
 * dzLinCtrlCanon() returns a pointer to \a t, if succeeding.
 * Otherwise, the null pointer is returned.
 *
 * dzLinPoleAssign() returns a pointer \a f, if succeeding.
 * Otherwise, the null pointer is returned.
 *
 * dzLinCreateObs() returns a pointer \a k, if succeeding.
 * Otherwise, the null pointer is returned.
 *
 * dzLinCtrlCanon() and dzLinPoleAssign() fail for a multiple-input system, and dzLinCreateObs() fails
 * for a multiple-output system.
 * \notes
 * Note that dzLinCtrlCanon() calculates "the inverse" of a
 * transformation matrix for convenience of implementation.
 * \sa
 * dzLinStateFeedback, dzLinObsUpdate
 */
__DZCO_EXPORT zMat dzLinCtrlCanon(const dzLin *c, zMat t);
__DZCO_EXPORT zMat dzLinPoleAssign(const dzLin *c, const zVec pole, zMat f);
__DZCO_EXPORT zMat dzLinCreateObs(const dzLin *c, const zVec pole, zMat k);

/*! \brief algebraic Riccati equation solver of linear system.
 *
 * dzLinRiccatiSolve() finds the stabilizing solution P of the algebraic Riccati equation
 *  Q + P A + A^T P - P B R^-1 B^T P = O
 * for the linear-quadratic optimal regulator of a linear system \a c, where A and B are the state
 * transition matrix and the input coefficient matrix of \a c, respectively. \a q is the weighting
 * matrix Q (n x n) to the state vector, which has to be symmetric and positive-semidefinite, and \a r
 * is the weighting matrix R (m x m) to the input vector, which has to be symmetric and
 * positive-definite. The solution is stored in \a p.
 * The equation is solved by zRiccatiSolve().
 * \return
 * dzLinRiccatiSolve() returns a pointer \a p if it succeeds. Otherwise, the null pointer is returned.
 * \sa
 * dzLinLQR, zRiccatiSolve
 */
__DZCO_EXPORT zMat dzLinRiccatiSolve(const dzLin *c, const zMat q, const zMat r, zMat p);

/*! \brief linear optimal regulator of linear system control.
 *
 * dzLinLQR() creates the linear-quadratic optimal regulator of \a c, namely, the feedback gain matrix
 * \a f = R^-1 B^T P (m x n), where P is the solution of the algebraic Riccati equation found by
 * dzLinRiccatiSolve(). \a q and \a r are the diagonal components of the weighting matrices Q to the
 * state vector and R to the input vector, respectively. All components of \a q should be more than or
 * equal to zero, and those of \a r must be positive.
 * \return
 * dzLinLQR() returns a pointer \a f, if succeeding.
 * Otherwise, the null pointer is returned.
 * \sa
 * dzLinStateFeedback, dzLinRiccatiSolve
 */
__DZCO_EXPORT zMat dzLinLQR(const dzLin *c, const zVec q, const zVec r, zMat f);

/*! \brief conversion from polynomial transfer function to linear system.
 *
 * dzTF2LinCtrlCanon() converts the given polynomial transfer
 * function \a tf to an equivalent single-input single-output
 * linear state equation and output equation in controllable
 * canonical form. The result is put into \a lin.
 *
 * dzTF2LinObsCanon() converts the given polynomial transfer
 * function \a tf to an equivalent single-input single-output
 * linear state equation and output equation in observable
 * canonical form. The result is put into \a lin.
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

/*! \brief read and print a linear system in ZTK format.
 *
 * dzLinFromZTK() reads the matrices A, B, C and D of a linear system \a lin from \a ztk, which are
 * specified by the keys a, b, c and d, respectively. A, B and C have to be all specified, or all
 * omitted. In the latter case, the system is a static gain, and D has to be specified. In the former
 * case, D can be omitted, and is regarded as a zero matrix.
 * If it fails, \a lin is left initialized, and the null pointer is returned. Otherwise, \a lin is
 * returned.
 *
 * dzLinFPrintZTK() prints a linear system \a lin to the current position of a file \a fp in ZTK format.
 */
__DZCO_EXPORT dzLin *dzLinFromZTK(dzLin *lin, ZTK *ztk);
__DZCO_EXPORT void dzLinFPrintZTK(FILE *fp, const dzLin *lin);

__END_DECLS

#endif /* __DZ_LIN_H__ */
