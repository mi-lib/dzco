/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf_ukf - unscented Kalman filter
 */

#ifndef __DZ_KF_UKF_H__
#define __DZ_KF_UKF_H__

/* NOTE: never include this header file in user programs. */

/*! \struct dzUKF
 * \brief continuous-discrete unscented Kalman filter of a nonlinear system.
 *
 * dzUKF estimates the state of a nonlinear system
 *  dx/dt = f(t,x,u) + w,
 *      y = h(t,x,u) + v
 * from the input u and the measurement y sampled at discrete times, where w is a white process noise
 * of which the intensity is Q, and v is a white measurement noise of which the covariance is R.
 * Instead of linearizing the system, it propagates the mean and the covariance through f and h at the
 * sigma points chosen by the scaled unscented transform with the parameters alpha, beta and kappa.
 * The 2n+1 sigma points for the mean x and the covariance P = L L^T are
 *  X_0 = x,  X_j = x + gamma l_j,  X_{n+j} = x - gamma l_j  (j=1,...,n),
 * where l_j is the j-th column of L, gamma = sqrt( n + lambda ) and lambda = alpha^2 ( n + kappa ) - n.
 * The weights for the mean and the covariance are
 *  Wm_0 = lambda / ( n + lambda ),  Wc_0 = Wm_0 + 1 - alpha^2 + beta,
 *  Wm_j = Wc_j = 1 / ( 2 ( n + lambda ) ).
 * The mean and the covariance are predicted by integrating
 *  dx/dt = sum_i Wm_i f(t,X_i,u),
 *  dP/dt = sum_i Wc_i { ( X_i - x ) f(t,X_i,u)^T + f(t,X_i,u) ( X_i - x )^T } + Q
 * with the sigma points chosen at every stage of the integration.
 * \sa
 * S. J. Julier, The Scaled Unscented Transformation, in Proceedings of the 2002 American Control
 * Conference, pp. 4555-4559, 2002.
 * S. Sarkka, On Unscented Kalman Filtering for State Estimation of Continuous-Time Nonlinear Systems,
 * IEEE Transactions on Automatic Control, 52(9), pp. 1631-1641, 2007.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzUKF ){
  dzNLin nlin;   /*!< nonlinear system model */
  dzKFData data; /*!< state estimate, covariances and working memory */
  double alpha;  /*!< parameter of the spread of the sigma points */
  double beta;   /*!< parameter of the prior knowledge of the distribution */
  double kappa;  /*!< secondary parameter of the spread of the sigma points */
  /*! \cond */
  double _gamma; /* scale of the sigma points */
  double _wm0;   /* weight of the center point for the mean */
  double _wc0;   /* weight of the center point for the covariance */
  double _wi;    /* weight of the other points */
  zVec _xp;      /* state estimate and covariance stacked for the integration */
  zMat _p;       /* working matrix for the factorization of the covariance */
  zMat _l;       /* factor of the covariance */
  zIndex _index; /* flags of the pivots chosen in the factorization */
  zIndex _sign;  /* signs of the pivots in the factorization */
  zVec _xs;      /* sigma point */
  zVec _f0;      /* state equation at the center point */
  zVec _fp;      /* state equation at a sigma point on the positive side */
  zVec _fm;      /* state equation at a sigma point on the negative side */
  zMat _ys;      /* predicted measurements at the sigma points */
  zVec _yhat;    /* predicted measurement */
  zVec _y;       /* temporary space for the measurement vector, which is not for users */
  zODE _ode;     /* integrator of the state estimate and the covariance */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief model, dimension, input size and measurement size of an unscented Kalman filter. */
#define dzUKFNLin(ukf)       ( &(ukf)->nlin )
#define dzUKFDim(ukf)        dzKFDataDim( &(ukf)->data )
#define dzUKFInputSize(ukf)  dzNLinInputSize( dzUKFNLin(ukf) )
#define dzUKFMeasSize(ukf)   dzKFDataMeasSize( &(ukf)->data )

/*! \brief state estimate, covariances and gain of an unscented Kalman filter.
 *
 * dzUKFState() and dzUKFCov() are the current state estimate and the covariance of the estimation
 * error of an unscented Kalman filter \a ukf, respectively.
 * dzUKFInitCov() is the initial covariance, to which the current one is reset by dzUKFReset(), while
 * the state estimate is reset to the zero vector. It is the identity matrix by default, and can be
 * given by users. An initial state estimate other than the zero vector can be given after the reset.
 * dzUKFProcNoiseCov() is the intensity Q of the process noise in continuous time, and
 * dzUKFMeasNoiseCov() is the covariance R of the measurement noise. They are the zero matrix and the
 * identity matrix by default, respectively.
 * dzUKFGain() is the Kalman gain used in the last correction.
 * dzUKFInnov() and dzUKFInnovCov() are the innovation, namely, the difference between the measurement and
 * the predicted one, and its covariance in the last correction, respectively. dzUKFNIS() is the
 * normalized innovation squared (NIS) e^T S^-1 e in the last correction, where e is the innovation and
 * S is its covariance, which follows the chi-square distribution with the degrees of freedom of the
 * measurement size if the filter is consistent. It is -1 if S was not positive definite.
 * dzUKFGate() is the gate of the NIS, beyond which a measurement is rejected as an outlier without
 * correcting the estimate. It is infinity by default, so that no measurement is rejected. It can be
 * set, e.g., for the 99% point of the chi-square distribution.
 * dzUKFMeasMask() is an array of boolean flags to enable the components of the measurement in the
 * correction, all of which are true by default. dzUKFMeasEnable() and dzUKFMeasDisable() enable and
 * disable the \a i-th component, respectively, and dzUKFMeasIsEnabled() checks if it is enabled. If some
 * components are disabled, e.g., when some sensors are not available, the estimate is corrected only
 * with the enabled components, for which the sizes of the innovation, its covariance and the Kalman
 * gain are reduced. The flags are kept until they are changed. If all the components are disabled, the
 * correction is skipped.
 */
#define dzUKFState(ukf)           dzKFDataState( &(ukf)->data )
#define dzUKFCov(ukf)             dzKFDataCov( &(ukf)->data )
#define dzUKFInitCov(ukf)         dzKFDataInitCov( &(ukf)->data )
#define dzUKFProcNoiseCov(ukf)    dzKFDataProcNoiseCov( &(ukf)->data )
#define dzUKFMeasNoiseCov(ukf)    dzKFDataMeasNoiseCov( &(ukf)->data )
#define dzUKFGain(ukf)            dzKFDataGain( &(ukf)->data )
#define dzUKFInnov(ukf)           dzKFDataInnov( &(ukf)->data )
#define dzUKFInnovCov(ukf)        dzKFDataInnovCov( &(ukf)->data )
#define dzUKFNIS(ukf)             dzKFDataNIS( &(ukf)->data )
#define dzUKFGate(ukf)            dzKFDataGate( &(ukf)->data )
#define dzUKFMeasMask(ukf)        dzKFDataMeasMask( &(ukf)->data )
#define dzUKFMeasEnable(ukf,i)    dzKFDataMeasEnable( &(ukf)->data, i )
#define dzUKFMeasDisable(ukf,i)   dzKFDataMeasDisable( &(ukf)->data, i )
#define dzUKFMeasIsEnabled(ukf,i) dzKFDataMeasIsEnabled( &(ukf)->data, i )

/*! \brief parameters of the unscented transform of an unscented Kalman filter.
 *
 * dzUKFAlpha(), dzUKFBeta() and dzUKFKappa() are the parameters alpha, beta and kappa of the unscented
 * transform of an unscented Kalman filter \a ukf, which are 1, 2 and 0 by default, respectively.
 * By default, the weight of the center point for the mean is zero, and all the weights for the
 * covariance are positive, so that the correction keeps the covariance positive semidefinite.
 *
 * dzUKFSetParam() sets the parameters of \a ukf for \a alpha, \a beta and \a kappa. \a alpha has to be
 * positive, and n + \a kappa has to be positive, where n is the dimension of the state.
 * \return
 * dzUKFSetParam() returns the true value if the parameters are valid. Otherwise, it returns the false
 * value without changing the parameters.
 */
#define dzUKFAlpha(ukf) ( (ukf)->alpha )
#define dzUKFBeta(ukf)  ( (ukf)->beta )
#define dzUKFKappa(ukf) ( (ukf)->kappa )
__DZCO_EXPORT bool dzUKFSetParam(dzUKF *ukf, double alpha, double beta, double kappa);

/*! \brief initialize, allocate and destroy an unscented Kalman filter.
 *
 * dzUKFInit() initializes an unscented Kalman filter \a ukf.
 *
 * dzUKFAlloc() allocates an unscented Kalman filter \a ukf of a nonlinear system with the methods \a com
 * and the data \a util assigned by users (see dzNLinCom). \a dim is the dimension of the state, \a insize
 * is the input size, and \a meassize is the measurement size, which is the output size of the system.
 * \a dim and \a meassize have to be positive, and \a insize has to be zero or positive. The Jacobian
 * matrices in \a com are not used.
 * All the working memory is allocated here, so that none of dzUKFReset(), dzUKFPredict(),
 * dzUKFCorrect() and dzUKFUpdate() allocates memory unless the methods given by users do.
 * The initial values, the covariances of noises and the parameters are set as described in
 * dzUKFState() and dzUKFAlpha().
 *
 * dzUKFDestroy() destroys the internal working space of \a ukf, and initializes \a ukf. \a com and
 * \a util are not freed.
 * \return
 * dzUKFInit() returns a pointer \a ukf.
 *
 * dzUKFAlloc() returns the true value if it succeeds. Otherwise, it returns the false value, and \a ukf
 * is left initialized.
 *
 * dzUKFDestroy() returns no value.
 */
__DZCO_EXPORT dzUKF *dzUKFInit(dzUKF *ukf);
__DZCO_EXPORT bool dzUKFAlloc(dzUKF *ukf, const dzNLinCom *com, void *util, int dim, int insize, int meassize);
__DZCO_EXPORT void dzUKFDestroy(dzUKF *ukf);

/*! \brief reset, predict and correct the estimate of an unscented Kalman filter.
 *
 * dzUKFReset() resets the state estimate of an unscented Kalman filter \a ukf for the zero vector, and
 * the covariance for the initial covariance.
 *
 * dzUKFPredict() predicts the state estimate and the covariance of \a ukf from the time \a t for a time
 * step \a dt, where the input \a input is held during the step, by integrating the equations described
 * in dzUKF with Runge-Kutta-Gill's method.
 *
 * dzUKFCorrect() corrects the state estimate x and the covariance P of \a ukf with a measurement \a meas
 * at the time \a t. The measurement is predicted at the sigma points X_i of the current estimate as
 *  Y_i = h(\a t,X_i,\a input),  yhat = sum_i Wm_i Y_i,
 * and the estimate is corrected as
 *  x <- x + K ( \a meas - yhat ),
 *  P <- P - K S K^T,
 * where K = Pxy S^-1 is the Kalman gain, Pxy = sum_i Wc_i ( X_i - x ) ( Y_i - yhat )^T is the cross
 * covariance of the state and the measurement, and S = sum_i Wc_i ( Y_i - yhat ) ( Y_i - yhat )^T + R
 * is the covariance of the innovation.
 *
 * dzUKFUpdate() predicts the estimate from the time \a t for a time step \a dt by dzUKFPredict(), and
 * then, corrects it with a measurement \a meas at the time \a t + \a dt by dzUKFCorrect().
 *
 * \a input has to be the null pointer if the system has no input.
 * If the covariance is degenerated, the sigma points are chosen only along the directions of nonzero
 * variances, which is equivalent to the above. A covariance in the intermediate stages of the
 * integration can be slightly indefinite if it is degenerated, for which the weights of the sigma
 * points along the directions of negative variances are negated.
 * \return
 * dzUKFReset() returns no value.
 *
 * dzUKFPredict() returns the true value if it succeeds. If the covariance is not positive semidefinite,
 * it returns the false value without modifying the estimate.
 *
 * dzUKFCorrect() returns the true value if it succeeds. If the covariance is not positive semidefinite,
 * the covariance of the innovation is not positive definite, or the measurement is rejected by the gate
 * (see dzUKFGate()), it returns the false value without modifying the estimate.
 *
 * dzUKFUpdate() returns the true value if both the prediction and the correction succeed. Otherwise,
 * it returns the false value. If the prediction fails, the correction is not conducted.
 * \notes
 * They do not check the sizes of the given vectors.
 * An instance of dzUKF cannot be updated in more than one thread at a time.
 */
__DZCO_EXPORT void dzUKFReset(dzUKF *ukf);
__DZCO_EXPORT bool dzUKFPredict(dzUKF *ukf, double t, const zVec input, double dt);
__DZCO_EXPORT bool dzUKFCorrect(dzUKF *ukf, double t, const zVec input, const zVec meas);
__DZCO_EXPORT bool dzUKFUpdate(dzUKF *ukf, double t, const zVec input, const zVec meas, double dt);

__END_DECLS

#endif /* __DZ_KF_UKF_H__ */
