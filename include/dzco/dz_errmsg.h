/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 */
/*! \file dz_errmsg.h
 * \brief error messages.
 * \author Zhidao
 */

#ifndef __DZ_ERRMSG_H__
#define __DZ_ERRMSG_H__

/* NOTE: never include this header file in user programs. */

/* warning message */

#define DZ_WARN_TF_FR_NOTCORRESPOND    "input freuency unmatch (%.10g / %.10g)."

#define DZ_WARN_SYS_INVALID_OUTPUTPORT "invalid output port of a system %s:%d."
#define DZ_WARN_SYS_INVALID_INPUTPORT  "invalid input port of a system %s:%d."
#define DZ_WARN_SYS_TYPE_UNFOUND       "cannot find a system type %s."
#define DZ_WARN_SYS_NAME_UNFOUND       "cannot find a system name %s."
#define DZ_WARN_SYS_ALREADYCONNECTED   "connection already determined, invalid token %s."

#define DZ_WARN_SYSARRAY_EMPTY         "empty array of systems specified."

/* error messages */

#define DZ_ERR_TF_UNABLE_CREATE        "cannot create a transfer function."
#define DZ_ERR_TF_INVALID_DEN          "invalid denominator."
#define DZ_ERR_TF_NONPROPER            "non-proper system."
#define DZ_ERR_TF_NEGATIVEDEG          "negative degree specified (numerator: %d, denominator: %d)."

#define DZ_ERR_LIN_UNCTRL              "system is not controllable."
#define DZ_ERR_LIN_UNASSIGNABLE_POLE   "cannot assign desired poles."
#define DZ_ERR_LIN_UNCONVERTIBLE_TF    "cannot convert a transfer function to linear system."
#define DZ_ERR_LIN_SIZMIS              "size mismatch of system matrices."
#define DZ_ERR_LIN_NEGATIVEDIM         "negative dimension %d specified."
#define DZ_ERR_LIN_ZERODIM             "zero-dimensional linear system, which is just a static gain."
#define DZ_ERR_LIN_INVALID_IOSIZE      "invalid input size %d and output size %d specified, which have to be positive."
#define DZ_ERR_LIN_NOT_SINGLEINPUT     "not a single-input linear system."
#define DZ_ERR_LIN_NOT_SINGLEOUTPUT    "not a single-output linear system."
#define DZ_ERR_LIN_LACKMAT             "system matrices lacking; a, b and c have to be all specified, or d has to be specified for a static gain."

#define DZ_ERR_KF_INVALID_SIZE         "invalid dimension %d and measurement size %d specified, which have to be positive."
#define DZ_ERR_KF_SIZMIS               "size mismatch of a covariance matrix (%d x %d), which has to be %d x %d."
#define DZ_ERR_KF_INNOVCOV_NOT_PD      "covariance of the innovation not positive definite."
#define DZ_ERR_EKF_ZTK_UNSUPPORTED     "extended Kalman filter cannot be described in ZTK format."
#define DZ_ERR_UKF_INVALID_PARAM       "invalid parameters alpha = %g and kappa = %g of the unscented transform for the dimension %d; alpha has to be positive, and the dimension plus kappa has to be positive."
#define DZ_ERR_UKF_COV_NOT_PSD         "covariance of the estimation error not positive semidefinite."
#define DZ_ERR_UKF_ZTK_UNSUPPORTED     "unscented Kalman filter cannot be described in ZTK format."
#define DZ_ERR_NLIN_INVALID_SIZE       "invalid dimension %d, input size %d and output size %d specified; the dimension and the output size have to be positive, and the input size has to be zero or positive."
#define DZ_ERR_NLIN_NOFUNC             "state equation or output equation of a nonlinear system not given."
#define DZ_ERR_NLIN_ZTK_UNSUPPORTED    "nonlinear system cannot be described in ZTK format."

#define DZ_ERR_IDENT_LAG_UNTRIGERRED   "trigger not found."
#define DZ_ERR_IDENT_LAG_INVALID_DATA  "invalid or too few data: %d samples triggered at %d."
#define DZ_ERR_IDENT_LAG_FAILED        "failed to identify a lag system."

#define DZ_ERR_SYS_TYPE_UNSPECIFIED    "type not specified."
#define DZ_ERR_SYS_MI_INVALID_INPUTNUM "invalid number of inputs %d specified, which has to be two or more."

#define DZ_ERR_SYS_TF_UNABLE_CONV      "unable to convert a linear system to a transfer function."

#define DZ_ERR_SYS_PID_NEGATIVEFGT     "negative forgetting factor %g specified."
#define DZ_ERR_SYS_PID_TOOLARGEFGT     "forgetting factor %g larger than 1 specified."

#define DZ_ERR_SYS_LAG_TOOSHORTTC      "too short time constant."

#define DZ_ERR_SYS_BW_ZEROORDER        "cannot create a zero-order filter."

#define DZ_ERR_FATAL                   "fatal error! - please report to the author."

#endif /* __DZ_ERRMSG_H__ */
