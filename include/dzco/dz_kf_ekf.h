/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_ekf - extended Kalman filter
 */

#ifndef __DZ_KF_EKF_H__
#define __DZ_KF_EKF_H__

/* NOTE: never include this header file in user programs. */

/*! \struct dzEKF
 * \brief continuous-discrete extended Kalman filter of a nonlinear system.
 *
 * dzEKF estimates the state of a nonlinear system
 *  dx/dt = f(t,x,u) + w,
 *      y = h(t,x,u) + v
 * from the input u and the measurement y sampled at discrete times, where w is a white process noise
 * of which the intensity is Q, and v is a white measurement noise of which the covariance is R.
 * The system is linearized about the state estimate with the Jacobian matrices F = df/dx and H = dh/dx.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzEKF ){
  dzNLin nlin;   /*!< nonlinear system model */
  dzKFData data; /*!< state estimate, covariances and working memory */
  /*! \cond */
  zVec _xp;      /* state estimate and covariance stacked for the integration */
  zVec _xs;      /* state estimate at a stage of the integration */
  zVec _dx;      /* time derivative of the state estimate at a stage of the integration */
  zMat _f;       /* Jacobian matrix of the state equation */
  zMat _h;       /* Jacobian matrix of the output equation */
  zVec _yhat;    /* predicted measurement */
  zVec _y;       /* temporary space for the measurement vector, which is not for users */
  zODE _ode;     /* integrator of the state estimate and the covariance */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief model, dimension, input size and measurement size of an extended Kalman filter. */
#define dzEKFNLin(ekf)       ( &(ekf)->nlin )
#define dzEKFDim(ekf)        dzKFDataDim( &(ekf)->data )
#define dzEKFInputSize(ekf)  dzNLinInputSize( dzEKFNLin(ekf) )
#define dzEKFMeasSize(ekf)   dzKFDataMeasSize( &(ekf)->data )

/*! \brief state estimate, covariances and gain of an extended Kalman filter.
 *
 * dzEKFState() and dzEKFCov() are the current state estimate and the covariance of the estimation
 * error of an extended Kalman filter \a ekf, respectively.
 * dzEKFInitCov() is the initial covariance, to which the current one is reset by dzEKFReset(), while
 * the state estimate is reset to the zero vector. It is the identity matrix by default, and can be
 * given by users. An initial state estimate other than the zero vector can be given after the reset.
 * dzEKFProcNoiseCov() is the intensity Q of the process noise in continuous time, and
 * dzEKFMeasNoiseCov() is the covariance R of the measurement noise. They are the zero matrix and the
 * identity matrix by default, respectively.
 * dzEKFGain() is the Kalman gain used in the last correction.
 */
#define dzEKFState(ekf)        ( (ekf)->data.x )
#define dzEKFCov(ekf)          ( (ekf)->data.p )
#define dzEKFInitCov(ekf)      ( (ekf)->data.p0 )
#define dzEKFProcNoiseCov(ekf) ( (ekf)->data.q )
#define dzEKFMeasNoiseCov(ekf) ( (ekf)->data.r )
#define dzEKFGain(ekf)         ( (ekf)->data.k )

/*! \brief initialize, allocate and destroy an extended Kalman filter.
 *
 * dzEKFInit() initializes an extended Kalman filter \a ekf.
 *
 * dzEKFAlloc() allocates an extended Kalman filter \a ekf of a nonlinear system with the methods \a com
 * and the data \a util assigned by users (see dzNLinCom). \a dim is the dimension of the state, \a insize
 * is the input size, and \a meassize is the measurement size, which is the output size of the system.
 * \a dim and \a meassize have to be positive, and \a insize has to be zero or positive. If the Jacobian
 * matrices are not given in \a com, they are computed numerically (see dzNLinStateJacobi()).
 * All the working memory is allocated here, so that none of dzEKFReset(), dzEKFPredict(),
 * dzEKFCorrect() and dzEKFUpdate() allocates memory unless the methods given by users do.
 * The initial values and the covariances of noises are set as described in dzEKFState().
 *
 * dzEKFDestroy() destroys the internal working space of \a ekf, and initializes \a ekf. \a com and
 * \a util are not freed.
 * \return
 * dzEKFInit() returns a pointer \a ekf.
 *
 * dzEKFAlloc() returns the true value if it succeeds. Otherwise, it returns the false value, and \a ekf
 * is left initialized.
 *
 * dzEKFDestroy() returns no value.
 */
__DZCO_EXPORT dzEKF *dzEKFInit(dzEKF *ekf);
__DZCO_EXPORT bool dzEKFAlloc(dzEKF *ekf, const dzNLinCom *com, void *util, int dim, int insize, int meassize);
__DZCO_EXPORT void dzEKFDestroy(dzEKF *ekf);

/*! \brief reset, predict and correct the estimate of an extended Kalman filter.
 *
 * dzEKFReset() resets the state estimate of an extended Kalman filter \a ekf for the zero vector, and
 * the covariance for the initial covariance.
 *
 * dzEKFPredict() predicts the state estimate x and the covariance P of \a ekf from the time \a t for a
 * time step \a dt, where the input \a input is held during the step, by integrating
 *  dx/dt = f(t,x,\a input),
 *  dP/dt = F P + P F^T + Q
 * with Runge-Kutta-Gill's method, where F is evaluated at every stage of the integration.
 *
 * dzEKFCorrect() corrects the state estimate and the covariance of \a ekf with a measurement \a meas at
 * the time \a t, where the measurement is predicted as h(\a t,x,\a input), and H is evaluated at the
 * current state estimate x. See dzKFDataCorrect() for the details.
 *
 * dzEKFUpdate() predicts the estimate from the time \a t for a time step \a dt by dzEKFPredict(), and
 * then, corrects it with a measurement \a meas at the time \a t + \a dt by dzEKFCorrect().
 *
 * \a input has to be the null pointer if the system has no input.
 * \return
 * dzEKFReset() returns no value.
 *
 * dzEKFPredict() always returns the true value, which is for the compatibility with the other variations
 * of Kalman filters.
 *
 * dzEKFCorrect() and dzEKFUpdate() return the true value if they succeed in the correction. If the
 * covariance of the innovation is not positive definite, they return the false value, where the
 * estimate is not corrected.
 * \notes
 * They do not check the sizes of the given vectors.
 * An instance of dzEKF cannot be updated in more than one thread at a time.
 */
__DZCO_EXPORT void dzEKFReset(dzEKF *ekf);
__DZCO_EXPORT bool dzEKFPredict(dzEKF *ekf, double t, const zVec input, double dt);
__DZCO_EXPORT bool dzEKFCorrect(dzEKF *ekf, double t, const zVec input, const zVec meas);
__DZCO_EXPORT bool dzEKFUpdate(dzEKF *ekf, double t, const zVec input, const zVec meas, double dt);

__END_DECLS

#endif /* __DZ_KF_EKF_H__ */
