#include <dzco/dz_ident_lag.h>

#define N    400
#define NUM   50
#define TOL  1.0e-6

/* step response of a system */
typedef struct{
  double t[N], r[N], y[N];
} data_t;

double fol(double t, double z)
{
  return 1 - exp( -t );
}

double sol(double t, double z)
{
  double d;

  if( z == 1 ) return 1 - exp( -t ) * ( 1 + t );
  d = sqrt( fabs( 1 - z*z ) );
  return z < 1 ?
    1 - exp( -z*t ) * ( cos( d*t ) + z * sin( d*t ) / d ) :
    1 - 0.5 / d * ( ( z + d ) * exp( -( z - d ) * t ) - ( z - d ) * exp( -( z + d ) * t ) );
}

/* generate a step response during span times the time constant. */
void generate(data_t *data, double (* f)(double,double), int trig, double span, double r0, double step, double y0, double tc, double z, double k, double noise)
{
  int i;

  for( i=0; i<N; i++ ){
    data->t[i] = span * tc * i / N;
    data->r[i] = r0;
    data->y[i] = y0 + noise * fabs( k * step ) * zRandF( -1, 1 );
    if( i >= trig ){
      data->r[i] += step;
      data->y[i] += k * step * f( ( data->t[i] - data->t[trig] ) / tc, z );
    }
  }
}

bool check(double val, double ref, double tol)
{
  return zIsTol( val - ref, tol * fabs( ref ) );
}

double rand_sign(double min, double max)
{
  return zRandI( 0, 1 ) == 0 ? zRandF( min, max ) : -zRandF( min, max );
}

/* identify random systems. The offsets have to be zero if trig is zero. */
bool check_fol(int trig, double span, double noise, double tol)
{
  data_t data;
  double tc, k, tc_ans, k_ans;
  int i;

  for( i=0; i<NUM; i++ ){
    tc_ans = pow( 10, zRandF( -2, 2 ) );
    k_ans = rand_sign( 0.1, 10 );
    generate( &data, fol, trig, span, trig > 0 ? zRandF(-5,5) : 0, rand_sign(0.5,5), trig > 0 ? zRandF(-5,5) : 0, tc_ans, 0, k_ans, noise );
    if( !dzIdentFOL( data.t, data.r, data.y, N, trig, &tc, &k ) ||
        !check( tc, tc_ans, tol ) || !check( k, k_ans, tol ) ){
      eprintf( "tc = %g / %g, k = %g / %g\n", tc, tc_ans, k, k_ans );
      return false;
    }
  }
  return true;
}

bool check_sol(int trig, double span, double z_min, double z_max, double noise, double tol)
{
  data_t data;
  double tc, z, k, tc_ans, z_ans, k_ans;
  int i;

  for( i=0; i<NUM; i++ ){
    tc_ans = pow( 10, zRandF( -2, 2 ) );
    z_ans = z_min == z_max ? z_min : zRandF( z_min, z_max );
    k_ans = rand_sign( 0.1, 10 );
    generate( &data, sol, trig, span, trig > 0 ? zRandF(-5,5) : 0, rand_sign(0.5,5), trig > 0 ? zRandF(-5,5) : 0, tc_ans, z_ans, k_ans, noise );
    if( !dzIdentSOL( data.t, data.r, data.y, N, trig, &tc, &z, &k ) ||
        !check( tc, tc_ans, tol ) || !check( z, z_ans, tol ) || !check( k, k_ans, tol ) ){
      eprintf( "tc = %g / %g, z = %g / %g, k = %g / %g\n", tc, tc_ans, z, z_ans, k, k_ans );
      return false;
    }
  }
  return true;
}

void assert_trig(void)
{
  double r[] = { 1, 1, 1, 1, 1, 2, 2, 3 };
  bool result;

  result = dzIdentTrig( r, 8 ) == 5;
  eprintf( "(an error message about the trigger is expected to follow.)\n" );
  if( dzIdentTrig( r, 5 ) != -1 ) result = false;
  zAssert( dzIdentTrig, result );
}

void assert_fol(void)
{
  zAssert( dzIdentFOL, check_fol( 50, 20, 0, TOL ) );
  zAssert( dzIdentFOL (triggered at the beginning), check_fol( 0, 20, 0, TOL ) );
  zAssert( dzIdentFOL (short record), check_fol( 10, 2, 0, TOL ) );
  zAssert( dzIdentFOL (long record), check_fol( 10, 100, 0, TOL ) );
  zAssert( dzIdentFOL (noise), check_fol( 50, 10, 0.02, 0.05 ) );
}

void assert_sol(void)
{
  zAssert( dzIdentSOL (underdamped), check_sol( 50, 20, 0.05, 0.95, 0, TOL ) );
  zAssert( dzIdentSOL (critically damped), check_sol( 50, 20, 1, 1, 0, TOL ) );
  zAssert( dzIdentSOL (overdamped), check_sol( 50, 20, 1.05, 3, 0, TOL ) );
  zAssert( dzIdentSOL (triggered at the beginning), check_sol( 0, 20, 0.05, 3, 0, TOL ) );
  zAssert( dzIdentSOL (short record), check_sol( 10, 3, 0.05, 3, 0, TOL ) );
  zAssert( dzIdentSOL (long record), check_sol( 10, 100, 0.05, 3, 0, TOL ) );
  zAssert( dzIdentSOL (noise), check_sol( 50, 20, 0.2, 0.8, 0.02, 0.05 ) );
}

/* the approximate identification from the response sampled finely until it gets steady */
void assert_approx(void)
{
  data_t data;
  double tc, z, k, tc_ans, z_ans, k_ans;
  int i, trig;
  bool result_fol = true, result_sol = true;

  for( i=0; i<NUM; i++ ){
    trig = i % 2 == 0 ? 0 : 20;
    tc_ans = pow( 10, zRandF( -2, 2 ) );
    k_ans = rand_sign( 0.1, 10 );
    z_ans = zRandF( 0.3, 0.7 );
    generate( &data, fol, trig, 10, trig > 0 ? zRandF(-5,5) : 0, rand_sign(0.5,5), trig > 0 ? zRandF(-5,5) : 0, tc_ans, 0, k_ans, 0 );
    dzIdentFOL1( data.t, data.r, data.y, N, trig, &tc, &k );
    if( !check( tc, tc_ans, 0.05 ) || !check( k, k_ans, 0.01 ) ) result_fol = false;
    generate( &data, sol, trig, 20, trig > 0 ? zRandF(-5,5) : 0, rand_sign(0.5,5), trig > 0 ? zRandF(-5,5) : 0, tc_ans, z_ans, k_ans, 0 );
    dzIdentSOL1( data.t, data.r, data.y, N, trig, &tc, &z, &k );
    if( !check( tc, tc_ans, 0.05 ) || !check( z, z_ans, 0.05 ) || !check( k, k_ans, 0.01 ) ) result_sol = false;
  }
  zAssert( dzIdentFOL1, result_fol );
  zAssert( dzIdentSOL1, result_sol );
}

void assert_fail(void)
{
  data_t data;
  double tc = -1, z = -1, k = -1;
  bool result;
  int i;

  eprintf( "(error messages about invalid data are expected to follow.)\n" );
  generate( &data, sol, 10, 20, 0, 1, 0, 1, 0.5, 1, 0 );
  result = !dzIdentFOL( data.t, data.r, data.y, N, -1, &tc, &k ) && /* not triggered */
           !dzIdentSOL( data.t, data.r, data.y, N, -1, &tc, &z, &k ) &&
           !dzIdentFOL( data.t, data.r, data.y, 12, 10, &tc, &k ) && /* too few data */
           !dzIdentSOL( data.t, data.r, data.y, 13, 10, &tc, &z, &k ) &&
           !dzIdentFOL( data.t, data.r, data.y, N, 20, &tc, &k ) && /* reference not changed */
           !dzIdentSOL( data.t, data.r, data.y, N, 20, &tc, &z, &k );
  for( i=0; i<N; i++ ) data.y[i] = 0; /* no response */
  if( dzIdentFOL( data.t, data.r, data.y, N, 10, &tc, &k ) ||
      dzIdentSOL( data.t, data.r, data.y, N, 10, &tc, &z, &k ) ) result = false;
  if( tc != -1 || z != -1 || k != -1 ) result = false; /* parameters not modified */
  zAssert( dzIdentFOL + dzIdentSOL (invalid data), result );
}

int main(void)
{
  zRandInit();
  assert_trig();
  assert_fol();
  assert_sol();
  assert_approx();
  assert_fail();
  return EXIT_SUCCESS;
}
