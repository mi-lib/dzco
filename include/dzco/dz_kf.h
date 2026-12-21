/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_kf - Kalman filters
 */

#ifndef __DZ_KF_H__
#define __DZ_KF_H__

#include <dzco/dz_lin.h>
#include <dzco/dz_nlin.h>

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
  zMat p0;  /*!< initial covariance of the estimation error (n x n) */
  zMat k;   /*!< Kalman gain used in the last correction (n x m) */
  zVec e;   /*!< innovation in the last correction (m) */
  zMat s;   /*!< covariance of the innovation in the last correction (m x m) */
  double nis;  /*!< normalized innovation squared in the last correction */
  double gate; /*!< gate of the normalized innovation squared to reject a measurement */
  bool *mask; /*!< flags to enable the components of the measurement in the correction (n_y) */
  /*! \cond */
  zMat _ph;      /* P H^T, or the cross covariance of the state and the measurement (n x n_y) */
  zMat _l;       /* Cholesky factor of the covariance of the innovation (n_y x n_y) */
  zIndex _index; /* index vector for the Cholesky factor (n_y) */
  zIndex _sel;   /* indices of the components of the measurement enabled by the mask (n_y) */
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

/*! \brief accessors to the members of the common data of Kalman filters.
 *
 * They are aliased by the accessors of each variation of Kalman filters. See dzKFState() and others in
 * dz_kf_kf.h for the meanings of the members.
 */
#define dzKFDataState(data)           ( (data)->x )
#define dzKFDataCov(data)             ( (data)->p )
#define dzKFDataInitCov(data)         ( (data)->p0 )
#define dzKFDataProcNoiseCov(data)    ( (data)->q )
#define dzKFDataMeasNoiseCov(data)    ( (data)->r )
#define dzKFDataGain(data)            ( (data)->k )
#define dzKFDataInnov(data)           ( (data)->e )
#define dzKFDataInnovCov(data)        ( (data)->s )
#define dzKFDataNIS(data)             ( (data)->nis )
#define dzKFDataGate(data)            ( (data)->gate )
#define dzKFDataMeasMask(data)        ( (data)->mask )
#define dzKFDataMeasEnable(data,i)    ( (data)->mask[i] = true )
#define dzKFDataMeasDisable(data,i)   ( (data)->mask[i] = false )
#define dzKFDataMeasIsEnabled(data,i) ( (data)->mask[i] )

/*! \brief initialize, allocate and destroy the common data of Kalman filters.
 *
 * dzKFDataInit() initializes the common data of Kalman filters \a data.
 *
 * dzKFDataAlloc() allocates the common data \a data with the dimension of the state \a dim and the
 * size of the measurement \a meassize, both of which have to be positive. It also allocates all the
 * working memory, so that neither dzKFDataReset() nor dzKFDataCorrect() allocates memory. The initial
 * covariance P0 is set for the identity matrix, the intensity of the process noise Q for the zero matrix, and the covariance of the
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
 * dzKFDataReset() sets the state estimate of \a data for the zero vector, and the covariance of the
 * estimation error for the initial covariance P0.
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
 * where S = H P H^T + R is the covariance of the innovation e = \a y - \a yhat, and the estimate is
 * updated as
 *  x <- x + K e,
 *  P <- ( I - K H ) P ( I - K H )^T + K R K^T,
 * where the latter form by Joseph keeps P symmetric and positive semidefinite against rounding errors.
 * Only the components of the measurement enabled by \a data->mask (true) are used, which are all
 * the components by default. Let m be the number of them. Then, e, S, H, R and K above are those for
 * the m components.
 * e and S are stored in \a data->e and \a data->s, respectively, of which the sizes are m. The
 * normalized innovation squared (NIS) e^T S^-1 e is stored in \a data->nis. If it exceeds the gate
 * \a data->gate, the measurement is rejected as an outlier. The gate is infinity by default, so that no
 * measurement is rejected.
 * It does not allocate any memory.
 * \return
 * dzKFDataCorrect() returns the true value if it succeeds. If no component is enabled by the mask, it
 * returns the true value without modifying the estimate, where \a data->nis is set for zero. If S is
 * not positive definite, or the measurement is rejected, it returns the false value without modifying
 * the estimate and the gain. If S is not positive definite, \a data->nis is set for -1.
 */
__DZCO_EXPORT bool dzKFDataCorrect(dzKFData *data, const zVec y, const zVec yhat, const zMat h);

/*! \cond */
/* internal functions shared by the variations of Kalman filters, which are not for users. */
__DZCO_EXPORT void _dzKFDataStack(const dzKFData *data, zVec xp);
__DZCO_EXPORT void _dzKFDataUnstack(dzKFData *data, const zVec xp);
__DZCO_EXPORT void _dzKFDataCovDiff(const dzKFData *data, const zMat f, const double *p, double *dp);
__DZCO_EXPORT void _dzKFDataResetSize(dzKFData *data);
__DZCO_EXPORT bool _dzKFDataCorrectCov(dzKFData *data, const zVec y, const zVec yhat);
/*! \endcond */

__END_DECLS

#include <dzco/dz_kf_kf.h>  /* Kalman filter of a linear system */
#include <dzco/dz_kf_ekf.h> /* extended Kalman filter */
#include <dzco/dz_kf_ukf.h> /* unscented Kalman filter */

#endif /* __DZ_KF_H__ */
