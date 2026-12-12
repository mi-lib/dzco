/* state estimation of a single-input single-output third-order system by a Kalman filter.
 * The actual system has parameters perturbed from the nominal model by about +-3% and its output
 * is contaminated by a uniform noise. The Kalman filter, based on the nominal model, estimates the
 * internal state from the noisy output starting from a wrong initial estimate. The state is updated
 * every DT, while the output is measured only once in MEAS_INTERVAL steps.
 *
 * output:
 *  time x1 x2 x3 y estimated-x1 estimated-x2 estimated-x3 estimated-y
 * where y is the latest measured output.
 *
 * % ./kf_test > kf.dat
 * % gnuplot
 * gnuplot> plot "kf.dat" u 1:5 w l t "y", "" u 1:9 w l t "estimated y"
 * gnuplot> plot "kf.dat" u 1:2 w l t "x1", "" u 1:6 w l t "estimated x1", "" u 1:3 w l t "x2", "" u 1:7 w l t "estimated x2", "" u 1:4 w l t "x3", "" u 1:8 w l t "estimated x3"
 */
#include <dzco/dz_kf.h>

#define DT    0.01
#define T_END 20.0
#define MEAS_INTERVAL 5 /* the output is measured once in this number of steps */

/* nominal model: y = B / ( s^3 + A2 s^2 + A1 s + A0 ) u, with a lightly-damped mode */
#define A0 4.0
#define A1 4.4
#define A2 1.4
#define B  4.0

#define PARAM_ERROR 0.03 /* relative error of the parameters of the actual system */
#define NOISE       0.1  /* amplitude of the measurement noise */

/* controllable canonical form of B / ( s^3 + a2 s^2 + a1 s + a0 ) */
void set_system(dzLin *lin, double a0, double a1, double a2, double b)
{
  zMatSetElemNC( lin->a, 0, 1, 1 );
  zMatSetElemNC( lin->a, 1, 2, 1 );
  zMatSetElemNC( lin->a, 2, 0,-a0 );
  zMatSetElemNC( lin->a, 2, 1,-a1 );
  zMatSetElemNC( lin->a, 2, 2,-a2 );
  zMatSetElemNC( lin->b, 2, 0, b );
  zMatSetElemNC( lin->c, 0, 0, 1 );
}

double perturb(double val)
{
  return val * ( 1 + zRandF(-PARAM_ERROR,PARAM_ERROR) );
}

double input(double t)
{
  return t < 10 ? ( (int)( t / 2.5 ) % 2 == 0 ? 1.0 : -1.0 ) : sin( 2 * t );
}

void output(double t, dzLin *sys, zVec y, dzKF *kf, zVec yhat)
{
  printf( "%g %g %g %g %g %g %g %g %g\n", t,
    zVecElemNC(sys->x,0), zVecElemNC(sys->x,1), zVecElemNC(sys->x,2), zVecElemNC(y,0),
    zVecElemNC(dzKFState(kf),0), zVecElemNC(dzKFState(kf),1), zVecElemNC(dzKFState(kf),2), zVecElemNC(yhat,0) );
}

int main(int argc, char *argv[])
{
  dzLin sys; /* actual system */
  dzKF kf;
  zVec u, y, yhat;
  double t;
  int i;

  zRandInit();
  /* actual system with perturbed parameters and a nonzero initial state */
  dzLinAlloc( &sys, 3, 1, 1 );
  set_system( &sys, perturb(A0), perturb(A1), perturb(A2), perturb(B) );
  zVecSetElemList( sys.x, 3.0, -4.0, 5.0 );
  /* Kalman filter based on the nominal model */
  dzKFAlloc( &kf, 3, 1, 1 );
  set_system( dzKFLin(&kf), A0, A1, A2, B );
  zMatSetElemNC( dzKFProcNoiseCov(&kf), 2, 2, 0.5 ); /* to absorb the modeling error */
  zMatSetElemNC( dzKFMeasNoiseCov(&kf), 0, 0, NOISE*NOISE/3 ); /* variance of the uniform noise */
  dzKFReset( &kf ); /* initial estimate = 0, initial covariance = identity */

  u = zVecAlloc( 1 );
  y = zVecAlloc( 1 );
  yhat = zVecAlloc( 1 );
  for( i=0; ( t = i * DT ) < T_END + zTOL; i++ ){
    zVecSetElemNC( u, 0, input( t ) );
    if( i % MEAS_INTERVAL == 0 ){ /* measurement and correction of the estimate */
      dzLinOutput( &sys, u, y );
      zVecElemNC(y,0) += zRandF(-NOISE,NOISE);
      dzKFCorrect( &kf, u, y );
    }
    zMulMatVec( dzKFLin(&kf)->c, dzKFState(&kf), yhat ); /* d = 0 */
    output( t, &sys, y, &kf, yhat );
    /* proceed the actual system and the estimate by one step */
    dzLinStateUpdate( &sys, u, DT );
    dzKFPredict( &kf, u, DT );
  }
  zVecFreeAtOnce( 3, u, y, yhat );
  dzKFDestroy( &kf );
  dzLinDestroy( &sys );
  return 0;
}
