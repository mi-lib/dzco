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
 * dzEKFInnov() and dzEKFInnovCov() are the innovation, namely, the difference between the measurement and
 * the predicted one, and its covariance in the last correction, respectively. dzEKFNIS() is the
 * normalized innovation squared (NIS) e^T S^-1 e in the last correction, where e is the innovation and
 * S is its covariance, which follows the chi-square distribution with the degrees of freedom of the
 * measurement size if the filter is consistent. It is -1 if S was not positive definite.
 * dzEKFGate() is the gate of the NIS, beyond which a measurement is rejected as an outlier without
 * correcting the estimate. It is infinity by default, so that no measurement is rejected. It can be
 * set, e.g., for the 99% point of the chi-square distribution.
 * dzEKFMeasMask() is an array of boolean flags to enable the components of the measurement in the
 * correction, all of which are true by default. dzEKFMeasEnable() and dzEKFMeasDisable() enable and
 * disable the \a i-th component, respectively, and dzEKFMeasIsEnabled() checks if it is enabled. If some
 * components are disabled, e.g., when some sensors are not available, the estimate is corrected only
 * with the enabled components, for which the sizes of the innovation, its covariance and the Kalman
 * gain are reduced. The flags are kept until they are changed. If all the components are disabled, the
 * correction is skipped.
 */
#define dzEKFState(ekf)           dzKFDataState( &(ekf)->data )
#define dzEKFCov(ekf)             dzKFDataCov( &(ekf)->data )
#define dzEKFInitCov(ekf)         dzKFDataInitCov( &(ekf)->data )
#define dzEKFProcNoiseCov(ekf)    dzKFDataProcNoiseCov( &(ekf)->data )
#define dzEKFMeasNoiseCov(ekf)    dzKFDataMeasNoiseCov( &(ekf)->data )
#define dzEKFGain(ekf)            dzKFDataGain( &(ekf)->data )
#define dzEKFInnov(ekf)           dzKFDataInnov( &(ekf)->data )
#define dzEKFInnovCov(ekf)        dzKFDataInnovCov( &(ekf)->data )
#define dzEKFNIS(ekf)             dzKFDataNIS( &(ekf)->data )
#define dzEKFGate(ekf)            dzKFDataGate( &(ekf)->data )
#define dzEKFMeasMask(ekf)        dzKFDataMeasMask( &(ekf)->data )
#define dzEKFMeasEnable(ekf,i)    dzKFDataMeasEnable( &(ekf)->data, i )
#define dzEKFMeasDisable(ekf,i)   dzKFDataMeasDisable( &(ekf)->data, i )
#define dzEKFMeasIsEnabled(ekf,i) dzKFDataMeasIsEnabled( &(ekf)->data, i )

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
 * covariance of the innovation is not positive definite, or the measurement is rejected by the gate
 * (see dzEKFGate()), they return the false value, where the estimate is not corrected.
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
