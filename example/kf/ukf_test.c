/* comparison of an extended Kalman filter and an unscented Kalman filter in the estimation of the swing
 * of a damped pendulum.
 * The pendulum, a point mass on a massless rod of length L, is released at rest from the horizontal
 * position THETA0 = 90 [deg] measured from the downward vertical, and swings with gradually decaying
 * amplitude due to the viscous friction at the pivot. Only the horizontal position of the mass
 * x = L sin theta is measured with a uniform noise once in MEAS_INTERVAL steps. Both filters estimate
 * the angle and the angular velocity from the noisy measurement starting from the estimate that the
 * pendulum is at rest hanging straight down.
 * Around the horizontal position, the measurement is insensitive to the angle, so that the extended
 * Kalman filter, which linearizes the measurement at the estimate, is misled for a while, while the
 * unscented Kalman filter, which evaluates the measurement at the sigma points spread around the
 * estimate, catches up with the actual swing quickly.
 *
 * output:
 *  time angle angular-velocity x EKF-angle EKF-angular-velocity UKF-angle UKF-angular-velocity
 * where the angles are in [deg], the angular velocities are in [rad/s], x is the latest measured
 * position in [m], and the estimated angles are normalized into [-180,180].
 *
 * % ./ukf_test > ukf.dat
 * % gnuplot
 * gnuplot> plot "ukf.dat" u 1:2 w l t "angle [deg]", "" u 1:5 w l t "EKF", "" u 1:7 w l t "UKF"
 * gnuplot> plot "ukf.dat" u 1:3 w l t "angular velocity [rad/s]", "" u 1:6 w l t "EKF", "" u 1:8 w l t "UKF"
 */
#include <dzco/dz_kf.h>

#define DT     0.01
#define T_END  10.0
#define MEAS_INTERVAL 5 /* the position is measured once in this number of steps */

#define G      9.8  /* acceleration of gravity [m/s^2] */
#define L      1.0  /* length of the pendulum [m] */
#define C      0.3  /* viscous friction coefficient [1/s] */
#define THETA0 90.0 /* initial angle [deg] */
#define NOISE  0.02 /* amplitude of the measurement noise [m] */

zVec pendulum_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  zVecSetElemNC( dx, 0, zVecElemNC(x,1) );
  zVecSetElemNC( dx, 1, -G/L*sin(zVecElemNC(x,0)) - C*zVecElemNC(x,1) );
  return dx;
}

zVec pendulum_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, L*sin(zVecElemNC(x,0)) );
  return y;
}

zMat pendulum_fx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  zMatSetElemNC( jac, 0, 0, 0 );
  zMatSetElemNC( jac, 0, 1, 1 );
  zMatSetElemNC( jac, 1, 0, -G/L*cos(zVecElemNC(x,0)) );
  zMatSetElemNC( jac, 1, 1, -C );
  return jac;
}

zMat pendulum_hx(double t, const zVec x, const zVec u, void *util, zMat jac)
{
  zMatSetElemNC( jac, 0, 0, L*cos(zVecElemNC(x,0)) );
  zMatSetElemNC( jac, 0, 1, 0 );
  return jac;
}

const dzNLinCom pendulum_com = { pendulum_f, pendulum_h, pendulum_fx, pendulum_hx };

/* angle normalized into [-180,180] in degree */
double angle_deg(double angle)
{
  return zRad2Deg( atan2( sin( angle ), cos( angle ) ) );
}

void output(double t, dzNLin *pendulum, zVec y, dzEKF *ekf, dzUKF *ukf)
{
  printf( "%g %g %g %g %g %g %g %g\n", t,
    zRad2Deg(zVecElemNC(pendulum->x,0)), zVecElemNC(pendulum->x,1), zVecElemNC(y,0),
    angle_deg(zVecElemNC(dzEKFState(ekf),0)), zVecElemNC(dzEKFState(ekf),1),
    angle_deg(zVecElemNC(dzUKFState(ukf),0)), zVecElemNC(dzUKFState(ukf),1) );
}

int main(int argc, char *argv[])
{
  dzNLin pendulum; /* actual pendulum */
  dzEKF ekf;
  dzUKF ukf;
  zVec y;
  double t;
  int i;

  zRandInit();
  /* actual pendulum released at rest from THETA0 */
  dzNLinAlloc( &pendulum, &pendulum_com, NULL, 2, 0, 1 );
  zVecSetElemList( pendulum.x, zDeg2Rad(THETA0), 0.0 );
  /* extended and unscented Kalman filters with the same covariances */
  dzEKFAlloc( &ekf, &pendulum_com, NULL, 2, 0, 1 );
  zMatSetElemNC( dzEKFProcNoiseCov(&ekf), 1, 1, 0.01 ); /* small uncertainty of the angular acceleration */
  zMatSetElemNC( dzEKFMeasNoiseCov(&ekf), 0, 0, NOISE*NOISE/3 ); /* variance of the uniform noise */
  dzEKFReset( &ekf ); /* initial estimate = 0, initial covariance = identity */
  dzUKFAlloc( &ukf, &pendulum_com, NULL, 2, 0, 1 );
  zMatCopy( dzEKFProcNoiseCov(&ekf), dzUKFProcNoiseCov(&ukf) );
  zMatCopy( dzEKFMeasNoiseCov(&ekf), dzUKFMeasNoiseCov(&ukf) );
  dzUKFReset( &ukf );

  y = zVecAlloc( 1 );
  for( i=0; ( t = i * DT ) < T_END + zTOL; i++ ){
    if( i % MEAS_INTERVAL == 0 ){ /* measurement and correction of the estimates */
      dzNLinOutput( &pendulum, t, pendulum.x, NULL, y );
      zVecElemNC(y,0) += zRandF(-NOISE,NOISE);
      dzEKFCorrect( &ekf, t, NULL, y );
      dzUKFCorrect( &ukf, t, NULL, y );
    }
    output( t, &pendulum, y, &ekf, &ukf );
    /* proceed the actual pendulum and the estimates by one step */
    dzNLinStateUpdate( &pendulum, t, NULL, DT );
    dzEKFPredict( &ekf, t, NULL, DT );
    dzUKFPredict( &ukf, t, NULL, DT );
  }
  zVecFree( y );
  dzEKFDestroy( &ekf );
  dzUKFDestroy( &ukf );
  dzNLinDestroy( &pendulum );
  return 0;
}
