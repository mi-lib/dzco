/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf - Kalman filter
 */

#ifndef __DZ_KF_H__
#define __DZ_KF_H__

#include <dzco/dz_lin.h>

/*! \struct dzKFData
 * \brief common data of Kalman filters.
 *
 * dzKFData holds the state estimate, the covariance of the estimation error and the covariances of
 * noises, which are common to the variations of Kalman filters, in addition to the working memory
 * for the correction of the estimate with a measurement.
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzKFData ){
  zVec x;   /*!< state estimate (n) */
  zMat p;   /*!< covariance of the estimation error (n x n) */
  zMat q;   /*!< intensity (power spectral density) of the process noise in continuous time (n x n) */
  zMat r;   /*!< covariance of the measurement noise (n_y x n_y) */
  zVec x0;  /*!< initial state estimate (n) */
  zMat p0;  /*!< initial covariance of the estimation error (n x n) */
  zMat k;   /*!< Kalman gain used in the last correction (n x n_y) */
  /*! \cond */
  zVec _e;       /* innovation (n_y) */
  zMat _ph;      /* P H^T (n x n_y) */
  zMat _s;       /* covariance of the innovation (n_y x n_y) */
  zMat _l;       /* Cholesky factor of the covariance of the innovation (n_y x n_y) */
  zIndex _index; /* index vector for the Cholesky factor (n_y) */
  zVec _b;       /* right-hand-side vector to compute the Kalman gain (n_y) */
  zVec _kr;      /* row vector of the Kalman gain (n_y) */
  zMat _m;       /* I - K H (n x n) */
  zMat _t;       /* working matrix (n x n) */
  zMat _krm;     /* K R (n x n_y) */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief dimension of the state and size of the measurement of the common data of Kalman filters. */
#define dzKFDataDim(data)     ( (data)->x ? zVecSizeNC((data)->x) : 0 )
#define dzKFDataMeasSize(data) ( (data)->r ? zMatRowSizeNC((data)->r) : 0 )

/*! \brief initialize, allocate and destroy the common data of Kalman filters.
 *
 * dzKFDataInit() initializes the common data of Kalman filters \a data.
 *
 * dzKFDataAlloc() allocates the common data \a data with the dimension of the state \a dim and the
 * size of the measurement \a meassize, both of which have to be positive. It also allocates all the
 * working memory, so that neither dzKFDataReset() nor dzKFDataCorrect() allocates memory. The initial
 * state estimate x0 and the initial covariance P0 are set for the zero vector and the identity matrix,
 * respectively, the intensity of the process noise Q for the zero matrix, and the covariance of the
 * measurement noise R for the identity matrix. Then, the estimate is reset by dzKFDataReset().
 *
 * dzKFDataDestroy() frees the memory of \a data, and initializes \a data.
 * \return
 * dzKFDataInit() returns a pointer \a data.
 *
 * dzKFDataAlloc() returns the true value if it succeeds. If \a dim or \a meassize is not positive, or it
 * fails to allocate memory, it returns the false value, and \a data is left initialized.
 *
 * dzKFDataDestroy() returns no value.
 */
__DZCO_EXPORT dzKFData *dzKFDataInit(dzKFData *data);
__DZCO_EXPORT bool dzKFDataAlloc(dzKFData *data, int dim, int meassize);
__DZCO_EXPORT void dzKFDataDestroy(dzKFData *data);

/*! \brief reset the estimate of the common data of Kalman filters.
 *
 * dzKFDataReset() sets the state estimate and the covariance of the estimation error of \a data for the
 * initial ones x0 and P0, respectively.
 * \return
 * dzKFDataReset() returns no value.
 */
__DZCO_EXPORT void dzKFDataReset(dzKFData *data);

/*! \brief correct the estimate with a measurement.
 *
 * dzKFDataCorrect() corrects the state estimate x and the covariance P of \a data with a measurement
 * \a y, where \a yhat is the measurement predicted from the current estimate, and \a h is the matrix H
 * (n_y x n) that linearly relates the state with the measurement. The Kalman gain is
 *  K = P H^T S^-1,
 * where S = H P H^T + R is the covariance of the innovation \a y - \a yhat, and the estimate is updated
 * as
 *  x <- x + K ( \a y - \a yhat ),
 *  P <- ( I - K H ) P ( I - K H )^T + K R K^T,
 * where the latter form by Joseph keeps P symmetric and positive semidefinite against rounding errors.
 * It does not allocate any memory.
 * \return
 * dzKFDataCorrect() returns the true value if it succeeds. If S is not positive definite, it returns
 * the false value without modifying the estimate.
 */
__DZCO_EXPORT bool dzKFDataCorrect(dzKFData *data, const zVec y, const zVec yhat, const zMat h);

__END_DECLS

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
 * dzKFInitState() and dzKFInitCov() are the initial state estimate and the initial covariance, to
 * which the current ones are reset by dzKFReset(). They are the zero vector and the identity matrix
 * by default, respectively, and can be given by users, e.g.,
 *  zMatSetElem( dzKFInitCov(kf), 0, 0, 10.0 );
 *  dzKFReset( kf );
 * dzKFProcNoiseCov() is the intensity Q of the process noise in continuous time, and dzKFMeasNoiseCov()
 * is the covariance R of the measurement noise. They are the zero matrix and the identity matrix by
 * default, respectively.
 * dzKFGain() is the Kalman gain used in the last correction.
 */
#define dzKFState(kf)        ( (kf)->data.x )
#define dzKFCov(kf)          ( (kf)->data.p )
#define dzKFInitState(kf)    ( (kf)->data.x0 )
#define dzKFInitCov(kf)      ( (kf)->data.p0 )
#define dzKFProcNoiseCov(kf) ( (kf)->data.q )
#define dzKFMeasNoiseCov(kf) ( (kf)->data.r )
#define dzKFGain(kf)         ( (kf)->data.k )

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
 * dzKFReset() resets the state estimate and the covariance of a Kalman filter \a kf for the initial
 * ones.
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
 * dzKFReset() and dzKFPredict() return no value.
 *
 * dzKFCorrect() and dzKFUpdate() return the true value if they succeed in the correction. If the
 * covariance of the innovation is not positive definite, they return the false value, where the
 * estimate is not corrected.
 * \notes
 * They do not check the sizes of the given vectors.
 */
__DZCO_EXPORT void dzKFReset(dzKF *kf);
__DZCO_EXPORT void dzKFPredict(dzKF *kf, const zVec input, double dt);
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
 * values described in dzKFState() are set. The model has to have a positive dimension. The initial
 * state estimate and the initial covariance are set for the zero vector and the identity matrix,
 * respectively.
 * If it fails, \a kf is left initialized, and the null pointer is returned. Otherwise, \a kf is
 * returned.
 *
 * dzKFFPrintZTK() prints a Kalman filter \a kf to the current position of a file \a fp in ZTK format.
 */
__DZCO_EXPORT dzKF *dzKFFromZTK(dzKF *kf, ZTK *ztk);
__DZCO_EXPORT void dzKFFPrintZTK(FILE *fp, const dzKF *kf);

__END_DECLS

#endif /* __DZ_KF_H__ */
