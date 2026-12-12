/* estimation of the swing of a damped pendulum by an extended Kalman filter.
 * The pendulum, a point mass on a massless rod of length L, is released at rest from THETA0 [deg]
 * measured from the downward vertical, and swings with gradually decaying amplitude due to the viscous
 * friction at the pivot. Only the horizontal position of the mass x = L sin theta is measured with a
 * uniform noise once in MEAS_INTERVAL steps. The extended Kalman filter estimates the angle and the
 * angular velocity from the noisy measurement starting from the estimate that the pendulum is at rest
 * hanging straight down. The state equation
 *  d theta / dt = omega
 *  d omega / dt = - ( G / L ) sin theta - C omega
 * and the measurement are nonlinear with respect to the angle.
 *
 * output:
 *  time angle[deg] angular-velocity[rad/s] x[m] estimated-angle[deg] estimated-angular-velocity[rad/s] estimated-x[m]
 * where x is the latest measured position.
 *
 * % ./ekf_test > ekf.dat
 * % gnuplot
 * gnuplot> plot "ekf.dat" u 1:4 w l t "measured x", "" u 1:7 w l t "estimated x"
 * gnuplot> plot "ekf.dat" u 1:2 w l t "angle [deg]", "" u 1:5 w l t "estimated angle [deg]"
 * gnuplot> plot "ekf.dat" u 1:3 w l t "angular velocity [rad/s]", "" u 1:6 w l t "estimated angular velocity [rad/s]"
 */
#include <dzco/dz_kf.h>

#define DT     0.01
#define T_END  10.0
#define MEAS_INTERVAL 5 /* the position is measured once in this number of steps */

#define G      9.8  /* acceleration of gravity [m/s^2] */
#define L      1.0  /* length of the pendulum [m] */
#define C      0.3  /* viscous friction coefficient [1/s] */
#define THETA0 60.0 /* initial angle [deg] */
#define NOISE  0.05 /* amplitude of the measurement noise [m] */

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

void output(double t, dzNLin *pendulum, zVec y, dzEKF *ekf, zVec yhat)
{
  printf( "%g %g %g %g %g %g %g\n", t,
    zRad2Deg(zVecElemNC(pendulum->x,0)), zVecElemNC(pendulum->x,1), zVecElemNC(y,0),
    zRad2Deg(zVecElemNC(dzEKFState(ekf),0)), zVecElemNC(dzEKFState(ekf),1), zVecElemNC(yhat,0) );
}

int main(int argc, char *argv[])
{
  dzNLin pendulum; /* actual pendulum */
  dzEKF ekf;
  zVec y, yhat;
  double t;
  int i;

  zRandInit();
  /* actual pendulum released at rest from THETA0 */
  dzNLinAlloc( &pendulum, &pendulum_com, NULL, 2, 0, 1 );
  zVecSetElemList( pendulum.x, zDeg2Rad(THETA0), 0.0 );
  /* extended Kalman filter */
  dzEKFAlloc( &ekf, &pendulum_com, NULL, 2, 0, 1 );
  zMatSetElemNC( dzEKFProcNoiseCov(&ekf), 1, 1, 0.01 ); /* small uncertainty of the angular acceleration */
  zMatSetElemNC( dzEKFMeasNoiseCov(&ekf), 0, 0, NOISE*NOISE/3 ); /* variance of the uniform noise */
  dzEKFReset( &ekf ); /* initial estimate = 0, initial covariance = identity */

  y = zVecAlloc( 1 );
  yhat = zVecAlloc( 1 );
  for( i=0; ( t = i * DT ) < T_END + zTOL; i++ ){
    if( i % MEAS_INTERVAL == 0 ){ /* measurement and correction of the estimate */
      dzNLinOutput( &pendulum, t, pendulum.x, NULL, y );
      zVecElemNC(y,0) += zRandF(-NOISE,NOISE);
      dzEKFCorrect( &ekf, t, NULL, y );
    }
    dzNLinOutput( &pendulum, t, dzEKFState(&ekf), NULL, yhat );
    output( t, &pendulum, y, &ekf, yhat );
    /* proceed the actual pendulum and the estimate by one step */
    dzNLinStateUpdate( &pendulum, t, NULL, DT );
    dzEKFPredict( &ekf, t, NULL, DT );
  }
  zVecFree( y );
  zVecFree( yhat );
  dzEKFDestroy( &ekf );
  dzNLinDestroy( &pendulum );
  return 0;
}
