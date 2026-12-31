/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_ident_lag - identify lag system
 */

#ifndef __DZ_IDENT_LAG_H__
#define __DZ_IDENT_LAG_H__

#include <dzco/dz_misc.h>

__BEGIN_DECLS

/*! \brief find trigger time stamp for system identification.
 *
 * dzIdentTrig() finds the reference data which is at the trigger
 * time of step response. For example, if the data set \a r with
 * the total number \a n is as follows, the result is 5:
 *   r[] = { 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, ... };
 * It is supposed that the referential value changes only once.
 * Namely, the second and later time of value changes are ignored.
 * \return
 * dzIdentTrig() returns the identifier of the trigger data.
 */
__DZCO_EXPORT int dzIdentTrig(double r[], int n);

/* ********************************************************** */
/* first-order-lag system identification
 * ********************************************************** */

/*! \brief identify first-order-lag system.
 *
 * dzIdentFOL1() and dzIdentFOL() identify the system parameters
 * which is modelled as a first-order-lag system from a log of
 * the step response.
 * \a t, \a r and \a y is the data set of time stamp, reference
 * and output log. \a n is the number of data.
 * \a trig'th data is regarded as that at the trigger time.
 *
 * The result is represented by a combination of time constant
 * and gain, which are put where are pointed by \a tc and \a gain,
 * respectively.
 *
 * dzIdentFOL1() approximately computes the time constant as the
 * time when the change of the output becomes over 63% of the final
 * one, and the gain as the ratio of the final changes of the output
 * and the reference.
 *
 * dzIdentFOL() finds the parameters that minimize the squared sum
 * of the output errors by Levenberg-Marquardt's method. It does not
 * require the initial guess. The output before the trigger is
 * supposed to be steady, and only the changes of the reference and
 * the output from those before the trigger are considered. They are
 * supposed to be zero if \a trig is zero.
 * \return
 * dzIdentFOL1() returns no value.
 *
 * dzIdentFOL() returns the true value if it succeeds to model the
 * system. It returns the false value without modifying the
 * parameters if
 *  - \a trig is negative, namely, the trigger is not found,
 *  - the number of data after the trigger is less than that of
 *    the parameters,
 *  - the reference does not change at the trigger,
 *  - the optimization does not converge, or
 *  - it fails to allocate internal workspace.
 */
__DZCO_EXPORT void dzIdentFOL1(double t[], double r[], double y[], int n, int trig, double *tc, double *gain);
__DZCO_EXPORT bool dzIdentFOL(double t[], double r[], double y[], int n, int trig, double *tc, double *gain);

/* ********************************************************** */
/* second-order-lag system identification
 * ********************************************************** */

/*! \brief identify second-order-lag system.
 *
 * dzIdentSOL1() and dzIdentSOL() identifies system parameters
 * which is modelled as a second-order-lag system from a log of
 * the step response.
 * \a t, \a r and \a y is the data set of time stamp, reference
 * and output log. \a n is the number of data.
 * \a trig'th data is regarded as that at the trigger time.
 *
 * The result is represented by a combination of time constant,
 * damping coefficient and gain, which are put where pointed by
 * \a tc, \a z and \a gain, respectively.
 *
 * dzIdentSOL1() approximately computes the time constant and
 * the damping coefficient from the peak time of the response,
 * and the gain as the ratio of the final changes of the output
 * and the reference. If the response does not overshoot, the
 * damping coefficient and the time constant are set for 1, which
 * is a dummy.
 *
 * dzIdentSOL() finds the parameters in the same way with
 * dzIdentFOL(). It is available for both underdamped and
 * overdamped systems. Note that the time constant and the damping
 * coefficient are sensitive to noise if the system is overdamped,
 * since the response is similar to that of a first-order-lag system.
 * In particular, the damping coefficient becomes extremely large for
 * the response of a first-order-lag system.
 * \return
 * dzIdentSOL1() returns no value.
 *
 * dzIdentSOL() returns the true value if it succeeds to model the
 * system. It returns the false value without modifying the
 * parameters if
 *  - \a trig is negative, namely, the trigger is not found,
 *  - the number of data after the trigger is less than that of
 *    the parameters,
 *  - the reference does not change at the trigger,
 *  - the optimization does not converge, or
 *  - it fails to allocate internal workspace.
 */
__DZCO_EXPORT void dzIdentSOL1(double t[], double r[], double y[], int n, int trig, double *tc, double *z, double *gain);
__DZCO_EXPORT bool dzIdentSOL(double t[], double r[], double y[], int n, int trig, double *tc, double *z, double *gain);

__END_DECLS

#endif /* __DZ_IDENT_LAG_H__ */
