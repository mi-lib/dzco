/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_kf - Kalman filter of a linear system
 */

#ifndef __DZ_KF_KF_H__
#define __DZ_KF_KF_H__

/* NOTE: never include this header file in user programs. */

/*! \struct dzKF
 * \brief continuous-discrete Kalman filter of a linear system.
 *
 * dzKF estimates the state of a linear system
 *  dx/dt = A x + B u + w,
 *      y = C x + D u + v
 * from the input u and the measurement y sampled at discrete times, where w is a white process noise
 * of which the intensity is Q, and v is a white measurement noise of which the covariance is R.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzKF ){
  dzLin lin;     /*!< linear system model */
  dzKFData data; /*!< state estimate, covariances and working memory */
  /*! \cond */
  zVec _xp;      /* state estimate and covariance stacked for the integration */
  zVec _bu;      /* B u */
  zVec _yhat;    /* predicted measurement */
  zVec _y;       /* temporary space for the measurement vector, which is not for users */
  zODE _ode;     /* integrator of the state estimate and the covariance */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief model, dimension, input size and measurement size of a Kalman filter. */
#define dzKFLin(kf)        ( &(kf)->lin )
#define dzKFDim(kf)        dzLinDim( dzKFLin(kf) )
#define dzKFInputSize(kf)  dzLinInputSize( dzKFLin(kf) )
#define dzKFMeasSize(kf)   dzLinOutputSize( dzKFLin(kf) )

/*! \brief state estimate, covariances and gain of a Kalman filter.
 *
 * dzKFState() and dzKFCov() are the current state estimate and the covariance of the estimation error
 * of a Kalman filter \a kf, respectively.
 * dzKFInitCov() is the initial covariance, to which the current one is reset by dzKFReset(), while
 * the state estimate is reset to the zero vector. It is the identity matrix by default, and can be
 * given by users. An initial state estimate other than the zero vector can be given after the reset,
 * e.g.,
 *  zMatSetElem( dzKFInitCov(kf), 0, 0, 10.0 );
 *  dzKFReset( kf );
 *  zVecSetElem( dzKFState(kf), 0, 1.0 );
 * dzKFProcNoiseCov() is the intensity Q of the process noise in continuous time, and dzKFMeasNoiseCov()
 * is the covariance R of the measurement noise. They are the zero matrix and the identity matrix by
 * default, respectively.
 * dzKFGain() is the Kalman gain used in the last correction.
 * dzKFInnov() and dzKFInnovCov() are the innovation, namely, the difference between the measurement and
 * the predicted one, and its covariance in the last correction, respectively. dzKFNIS() is the
 * normalized innovation squared (NIS) e^T S^-1 e in the last correction, where e is the innovation and
 * S is its covariance, which follows the chi-square distribution with the degrees of freedom of the
 * measurement size if the filter is consistent. It is -1 if S was not positive definite.
 * dzKFGate() is the gate of the NIS, beyond which a measurement is rejected as an outlier without
 * correcting the estimate. It is infinity by default, so that no measurement is rejected. It can be
 * set, e.g., for the 99% point of the chi-square distribution.
 * dzKFMeasMask() is an array of boolean flags to enable the components of the measurement in the
 * correction, all of which are true by default. dzKFMeasEnable() and dzKFMeasDisable() enable and
 * disable the \a i-th component, respectively, and dzKFMeasIsEnabled() checks if it is enabled. If some
 * components are disabled, e.g., when some sensors are not available, the estimate is corrected only
 * with the enabled components, for which the sizes of the innovation, its covariance and the Kalman
 * gain are reduced. The flags are kept until they are changed. If all the components are disabled, the
 * correction is skipped.
 */
#define dzKFState(kf)           dzKFDataState( &(kf)->data )
#define dzKFCov(kf)             dzKFDataCov( &(kf)->data )
#define dzKFInitCov(kf)         dzKFDataInitCov( &(kf)->data )
#define dzKFProcNoiseCov(kf)    dzKFDataProcNoiseCov( &(kf)->data )
#define dzKFMeasNoiseCov(kf)    dzKFDataMeasNoiseCov( &(kf)->data )
#define dzKFGain(kf)            dzKFDataGain( &(kf)->data )
#define dzKFInnov(kf)           dzKFDataInnov( &(kf)->data )
#define dzKFInnovCov(kf)        dzKFDataInnovCov( &(kf)->data )
#define dzKFNIS(kf)             dzKFDataNIS( &(kf)->data )
#define dzKFGate(kf)            dzKFDataGate( &(kf)->data )
#define dzKFMeasMask(kf)        dzKFDataMeasMask( &(kf)->data )
#define dzKFMeasEnable(kf,i)    dzKFDataMeasEnable( &(kf)->data, i )
#define dzKFMeasDisable(kf,i)   dzKFDataMeasDisable( &(kf)->data, i )
#define dzKFMeasIsEnabled(kf,i) dzKFDataMeasIsEnabled( &(kf)->data, i )

/*! \brief initialize, allocate and destroy a Kalman filter.
 *
 * dzKFInit() initializes a Kalman filter \a kf.
 *
 * dzKFAlloc() allocates a Kalman filter \a kf of a linear system with the dimension of the state \a dim,
 * the input size \a insize and the measurement size \a meassize, all of which have to be positive.
 * The system matrices are to be set through dzKFLin() afterward. All the working memory is allocated
 * here, so that none of dzKFReset(), dzKFPredict(), dzKFCorrect() and dzKFUpdate() allocates memory.
 * The initial values and the covariances of noises are set as described in dzKFState().
 *
 * dzKFDestroy() destroys the internal working space of \a kf, and initializes \a kf.
 * \return
 * dzKFInit() returns a pointer \a kf.
 *
 * dzKFAlloc() returns the true value if it succeeds. Otherwise, it returns the false value, and \a kf
 * is left initialized.
 *
 * dzKFDestroy() returns no value.
 */
__DZCO_EXPORT dzKF *dzKFInit(dzKF *kf);
__DZCO_EXPORT bool dzKFAlloc(dzKF *kf, int dim, int insize, int meassize);
__DZCO_EXPORT void dzKFDestroy(dzKF *kf);

/*! \brief reset, predict and correct the estimate of a Kalman filter.
 *
 * dzKFReset() resets the state estimate of a Kalman filter \a kf for the zero vector, and the
 * covariance for the initial covariance.
 *
 * dzKFPredict() predicts the state estimate x and the covariance P of \a kf after a time step \a dt,
 * where the input \a input is held during the step, by integrating
 *  dx/dt = A x + B \a input,
 *  dP/dt = A P + P A^T + Q
 * with Runge-Kutta-Gill's method.
 *
 * dzKFCorrect() corrects the state estimate and the covariance of \a kf with a measurement \a meas,
 * where the measurement is predicted as C x + D \a input. See dzKFDataCorrect() for the details.
 *
 * dzKFUpdate() predicts the estimate after a time step \a dt by dzKFPredict(), and then, corrects it
 * with a measurement \a meas at the end of the step by dzKFCorrect().
 *
 * None of them allocates memory.
 * \return
 * dzKFReset() returns no value.
 *
 * dzKFPredict() always returns the true value, which is for the compatibility with the other variations
 * of Kalman filters.
 *
 * dzKFCorrect() and dzKFUpdate() return the true value if they succeed in the correction. If the
 * covariance of the innovation is not positive definite, or the measurement is rejected by the gate
 * (see dzKFGate()), they return the false value, where the estimate is not corrected.
 * \notes
 * They do not check the sizes of the given vectors.
 */
__DZCO_EXPORT void dzKFReset(dzKF *kf);
__DZCO_EXPORT bool dzKFPredict(dzKF *kf, const zVec input, double dt);
__DZCO_EXPORT bool dzKFCorrect(dzKF *kf, const zVec input, const zVec meas);
__DZCO_EXPORT bool dzKFUpdate(dzKF *kf, const zVec input, const zVec meas, double dt);

/* ZTK */

#define ZTK_KEY_DZCO_KF_Q "q"
#define ZTK_KEY_DZCO_KF_R "r"

/*! \brief read and print a Kalman filter in ZTK format.
 *
 * dzKFFromZTK() reads the linear system model of a Kalman filter \a kf in the same way with
 * dzLinFromZTK(), and the intensity of the process noise and the covariance of the measurement noise,
 * which are specified by the keys q and r, respectively. q and r can be omitted, for which the default
 * values described in dzKFState() are set. The model has to have a positive dimension. The state
 * estimate and the initial covariance are set for the zero vector and the identity matrix,
 * respectively.
 * If it fails, \a kf is left initialized, and the null pointer is returned. Otherwise, \a kf is
 * returned.
 *
 * dzKFFPrintZTK() prints a Kalman filter \a kf to the current position of a file \a fp in ZTK format.
 */
__DZCO_EXPORT dzKF *dzKFFromZTK(dzKF *kf, ZTK *ztk);
__DZCO_EXPORT void dzKFFPrintZTK(FILE *fp, const dzKF *kf);

__END_DECLS

#endif /* __DZ_KF_KF_H__ */
