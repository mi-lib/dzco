/* swing of a damped pendulum released from a high position.
 * The pendulum, a point mass on a massless rod of length L, is released at rest from THETA0 [deg]
 * measured from the downward vertical. It swings back and forth with gradually decaying amplitude due
 * to the viscous friction at the pivot, and finally comes to rest hanging straight down.
 * The state equation is nonlinear:
 *  d theta / dt = omega
 *  d omega / dt = - ( G / L ) sin theta - C omega
 * and the output is the position (x, y) of the mass, where the pivot is at the origin and y is upward.
 *
 * output:
 *  time angle[deg] angular-velocity[rad/s] x[m] y[m]
 *
 * % ./pendulum_test > pendulum.dat
 * % gnuplot
 * gnuplot> plot "pendulum.dat" u 1:2 w l t "angle [deg]"
 * gnuplot> set size ratio -1
 * gnuplot> plot "pendulum.dat" u 4:5 w l t "trajectory of the mass"
 */
#include <dzco/dz_nlin.h>

#define DT     0.01
#define T_END  20.0

#define G      9.8   /* acceleration of gravity [m/s^2] */
#define L      1.0   /* length of the pendulum [m] */
#define C      0.3   /* viscous friction coefficient [1/s] */
#define THETA0 150.0 /* initial angle [deg] */

zVec pendulum_f(double t, const zVec x, const zVec u, void *util, zVec dx)
{
  zVecSetElemNC( dx, 0, zVecElemNC(x,1) );
  zVecSetElemNC( dx, 1, -G/L*sin(zVecElemNC(x,0)) - C*zVecElemNC(x,1) );
  return dx;
}

zVec pendulum_h(double t, const zVec x, const zVec u, void *util, zVec y)
{
  zVecSetElemNC( y, 0, L*sin(zVecElemNC(x,0)) );
  zVecSetElemNC( y, 1,-L*cos(zVecElemNC(x,0)) );
  return y;
}

dzNLinCom pendulum_com = { pendulum_f, pendulum_h, NULL, NULL };

int main(int argc, char *argv[])
{
  dzNLin pendulum;
  zVec y;
  double t;
  int i;

  /* two states (angle and angular velocity), no input and two outputs (position of the mass) */
  if( !dzNLinAlloc( &pendulum, &pendulum_com, NULL, 2, 0, 2 ) ) return EXIT_FAILURE;
  zVecSetElemNC( pendulum.x, 0, zDeg2Rad(THETA0) );
  y = zVecAlloc( 2 );
  for( i=0; ( t = i * DT ) < T_END + zTOL; i++ ){
    dzNLinOutput( &pendulum, t, pendulum.x, NULL, y );
    printf( "%g %g %g %g %g\n", t, zRad2Deg(zVecElemNC(pendulum.x,0)), zVecElemNC(pendulum.x,1), zVecElemNC(y,0), zVecElemNC(y,1) );
    dzNLinStateUpdate( &pendulum, t, NULL, DT );
  }
  zVecFree( y );
  dzNLinDestroy( &pendulum );
  return EXIT_SUCCESS;
}
