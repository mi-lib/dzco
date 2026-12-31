/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_ident_lag - identify lag system
 */

#include <dzco/dz_ident_lag.h>

/* find trigger time stamp for system identification. */
int dzIdentTrig(double r[], int n)
{
  double r_old;
  int i;

  r_old = r[0];
  for( i=1; i<n; i++ ){
    if( !zIsTiny( r[i] - r_old ) ) return i;
    r_old = r[i];
  }
  ZRUNERROR( DZ_ERR_IDENT_LAG_UNTRIGERRED );
  return -1;
}

/* initial values of reference and output before the trigger. The output is averaged to reduce noise. */
static void _dzIdentLagOffset(const double r[], const double y[], int trig, double *r0, double *y0)
{
  int i;

  *r0 = *y0 = 0;
  if( trig <= 0 ) return;
  *r0 = r[trig-1];
  for( i=0; i<trig; i++ ) *y0 += y[i];
  *y0 /= trig;
}

/* ********************************************************** */
/* least square identification common to lag systems
 * The step response is modelled as y = y0 + k (r-r0) s(t;p), where s is the unit step response with
 * a shape parameter p, which consists of logarithms to keep the original parameters positive.
 * Since the optimal gain k for a given p is k = <s,y>/<s,s>, only p is searched for by
 * Levenberg-Marquardt's method (the variable projection, G. H. Golub and V. Pereyra, 1973).
 * ********************************************************** */

#define DZ_IDENT_LAG_SHAPE_DIM_MAX 2

/* interval of the logarithmic grid to find the initial guess */
#define DZ_IDENT_LAG_GRID_RATIO_TIME 2.0
#define DZ_IDENT_LAG_GRID_RATIO_DAMP 4.0
#define DZ_IDENT_LAG_GRID_DAMP_MIN   0.05
#define DZ_IDENT_LAG_GRID_DAMP_NUM   5

/* tolerance of the shape parameter */
#define DZ_IDENT_LAG_TOL 1.0e-10

typedef struct{
  const double *t; /* time stamps of sampled data */
  const double *y; /* sampled output data */
  int n;           /* number of samples */
  int trig;        /* trigger stamp */
  double y0;       /* output before the trigger */
  double step;     /* step of reference */
  /* unit step response at time t from the trigger and its derivatives with respect to p */
  double (* response)(double t, const zVec p, double ds[]);
  double gain;     /* optimal gain for the last evaluated p */
} _dzIdentLag;

/* optimal gain for a shape parameter p, which is zero if the response is not evaluable. */
static double _dzIdentLagGain(_dzIdentLag *ident, const zVec p)
{
  double s, ss = 0, sy = 0, ds[DZ_IDENT_LAG_SHAPE_DIM_MAX];
  int i;

  for( i=ident->trig; i<ident->n; i++ ){
    s = ident->step * ident->response( ident->t[i]-ident->t[ident->trig], p, ds );
    ss += s * s;
    sy += s * ( ident->y[i] - ident->y0 );
  }
  return ( ident->gain = ss > 0 ? sy / ss : 0 );
}

/* a half of the squared sum of residuals. */
static double _dzIdentLagEval(const zVec p, void *util)
{
  _dzIdentLag *ident;
  double e, eval = 0, ds[DZ_IDENT_LAG_SHAPE_DIM_MAX];
  int i;

  ident = (_dzIdentLag *)util;
  _dzIdentLagGain( ident, p );
  for( i=ident->trig; i<ident->n; i++ ){
    e = ident->y[i] - ident->y0 -
      ident->gain * ident->step * ident->response( ident->t[i]-ident->t[ident->trig], p, ds );
    eval += e * e;
  }
  return 0.5 * eval;
}

/* gradient vector of the evaluation function. The derivative of the gain does not appear, since the
 * residual is orthogonal to the response at the optimal gain. */
static zVec _dzIdentLagGrad(const zVec p, zVec g, void *util)
{
  _dzIdentLag *ident;
  double k, e, ds[DZ_IDENT_LAG_SHAPE_DIM_MAX];
  int i, j;

  ident = (_dzIdentLag *)util;
  k = _dzIdentLagGain( ident, p ) * ident->step;
  zVecZero( g );
  for( i=ident->trig; i<ident->n; i++ ){
    e = ident->y[i] - ident->y0 - k * ident->response( ident->t[i]-ident->t[ident->trig], p, ds );
    for( j=0; j<zVecSizeNC(g); j++ )
      zVecElemNC(g,j) -= k * ds[j] * e;
  }
  return g;
}

/* Gauss-Newton approximation of the Hessian matrix of the evaluation function, where the components of
 * the derivatives of the response along the response are removed, since they are absorbed by the gain
 * (L. Kaufman, 1975). */
static zMat _dzIdentLagHess(const zVec p, zMat h, void *util)
{
  _dzIdentLag *ident;
  double k, s, ss = 0, sd[DZ_IDENT_LAG_SHAPE_DIM_MAX], ds[DZ_IDENT_LAG_SHAPE_DIM_MAX];
  int i, j, l;

  ident = (_dzIdentLag *)util;
  k = _dzIdentLagGain( ident, p ) * ident->step;
  zMatZero( h );
  for( j=0; j<zMatRowSizeNC(h); j++ ) sd[j] = 0;
  for( i=ident->trig; i<ident->n; i++ ){
    s = ident->response( ident->t[i]-ident->t[ident->trig], p, ds );
    ss += s * s;
    for( j=0; j<zMatRowSizeNC(h); j++ ){
      sd[j] += s * ds[j];
      for( l=0; l<=j; l++ )
        zMatElemNC(h,j,l) += ds[j] * ds[l];
    }
  }
  for( j=0; j<zMatRowSizeNC(h); j++ )
    for( l=0; l<=j; l++ ){
      if( ss > 0 ) zMatElemNC(h,j,l) -= sd[j] * sd[l] / ss;
      zMatElemNC(h,j,l) *= k * k;
      zMatSetElemNC( h, l, j, zMatElemNC(h,j,l) );
    }
  return h;
}

/* find the initial guess of the shape parameter p on a grid. The first component is the logarithm of a
 * time scale from the mean sampling interval to a few times the length of the record. The second one,
 * if it exists, is the logarithm of a damping coefficient. */
static bool _dzIdentLagGuess(_dzIdentLag *ident, zVec p)
{
  double span, scale, eval, eval_min = HUGE_VAL;
  zVec q;
  int i, num;

  if( !( q = zVecAlloc( zVecSizeNC(p) ) ) ) return false;
  span = ident->t[ident->n-1] - ident->t[ident->trig];
  num = zVecSizeNC(p) > 1 ? DZ_IDENT_LAG_GRID_DAMP_NUM : 1;
  for( scale=4*span; scale*(ident->n-ident->trig)>span; scale/=DZ_IDENT_LAG_GRID_RATIO_TIME )
    for( i=0; i<num; i++ ){
      zVecSetElemNC( q, 0, log( scale ) );
      if( num > 1 )
        zVecSetElemNC( q, 1, log( DZ_IDENT_LAG_GRID_DAMP_MIN ) + i * log( DZ_IDENT_LAG_GRID_RATIO_DAMP ) );
      if( ( eval = _dzIdentLagEval( q, ident ) ) < eval_min ){
        eval_min = eval;
        zVecCopyNC( q, p );
      }
    }
  zVecFree( q );
  return eval_min < HUGE_VAL;
}

/* identify a lag system. The optimal shape parameter is put into p, and the gain into ident. */
static bool _dzIdentLagSolve(_dzIdentLag *ident, const double t[], const double r[], const double y[], int n, int trig, double (* response)(double,const zVec,double[]), zVec p)
{
  zOptDM opt;
  double r0;
  bool ret = false;

  /* the number of samples after the trigger, where the response is zero, has to be at least that of
   * the parameters including the gain. */
  if( trig < 0 || n - trig - 1 < zVecSizeNC(p) + 1 || !( t[n-1] > t[trig] ) ){
    ZRUNERROR( DZ_ERR_IDENT_LAG_INVALID_DATA, n, trig );
    return false;
  }
  ident->t = t;
  ident->y = y;
  ident->n = n;
  ident->trig = trig;
  ident->response = response;
  _dzIdentLagOffset( r, y, trig, &r0, &ident->y0 );
  if( zIsTiny( ident->step = r[trig] - r0 ) ){
    ZRUNERROR( DZ_ERR_IDENT_LAG_UNTRIGERRED );
    return false;
  }
  if( !zOptDMCreate( &opt, zVecSizeNC(p), _dzIdentLagEval, _dzIdentLagGrad, _dzIdentLagHess ) ) return false;
  if( zOptDMAssignLM( &opt, "grad", "DS", 0 ) && _dzIdentLagGuess( ident, p ) &&
      zOptDMSolve( &opt, p, ident, DZ_IDENT_LAG_TOL, 0, NULL ) >= 0 )
    ret = _dzIdentLagGain( ident, p ) != 0;
  zOptDMDestroy( &opt );
  if( !ret ) ZRUNERROR( DZ_ERR_IDENT_LAG_FAILED );
  return ret;
}

/* ********************************************************** */
/* first-order-lag system identification
 * ********************************************************** */

/* initial estimation of first-order-lag system parameters. */
void dzIdentFOL1(double t[], double r[], double y[], int n, int trig, double *tc, double *gain)
{
  int i;
  double r0, y0;

  _dzIdentLagOffset( r, y, trig, &r0, &y0 );
  /* gain */
  *gain = ( y[n-1] - y0 ) / ( r[n-1] - r0 );
  /* time constant */
  for( i=trig; i<n; i++ )
    if( ( y[i] - y0 ) / ( y[n-1] - y0 ) > 0.63 ){
      *tc = t[i] - t[trig];
      return;
    }
  *tc = t[n-1] - t[trig]; /* out of range */
}

/* unit step response of first-order-lag system with the shape parameter ( log(tc) ). */
static double _dzIdentFOLResponse(double t, const zVec p, double ds[])
{
  double e;

  t *= exp( -zVecElemNC(p,0) );
  e = exp( -t );
  ds[0] = -t * e;
  return 1 - e;
}

/* identify first-order-lag system (time constant and gain). */
bool dzIdentFOL(double t[], double r[], double y[], int n, int trig, double *tc, double *gain)
{
  _dzIdentLag ident;
  zVec p;
  bool ret;

  if( !( p = zVecAlloc( 1 ) ) ) return false;
  if( ( ret = _dzIdentLagSolve( &ident, t, r, y, n, trig, _dzIdentFOLResponse, p ) ) ){
    *tc = exp( zVecElemNC(p,0) );
    *gain = ident.gain;
  }
  zVecFree( p );
  return ret;
}

/* ********************************************************** */
/* second-order-lag system identification
 * ********************************************************** */

/* find peak time stamp for system identification. */
static int _dzIdentSOLPeak(double y[], int n, int trig, double y0)
{
  double y_max, val;
  int i, peak;

  y_max = fabs( y[( peak = trig )] - y0 );
  for( i=trig+1; i<n; i++ )
    if( ( val = fabs( y[i] - y0 ) ) >= y_max ){
      peak = i;
      y_max = val;
    }
  return peak;
}

/* initial estimation of second-order-lag system parameters. */
void dzIdentSOL1(double t[], double r[], double y[], int n, int trig, double *tc, double *z, double *gain)
{
  int peak;
  double p, r0, y0;

  _dzIdentLagOffset( r, y, trig, &r0, &y0 );
  peak = _dzIdentSOLPeak( y, n, trig, y0 );
  /* gain */
  *gain = ( y[n-1] - y0 ) / ( r[n-1] - r0 );
  /* damping coefficient */
  p = ( y[peak] - y[n-1] ) / ( y[n-1] - y0 );
  if( zIsTiny( p ) ){
    *z = 1.0; /* critical damping */
    *tc = 1.0; /* dummy time constant */
  } else{
    p = log( fabs(p) );
    *z = -p / sqrt( zSqr(p) + zSqr(zPI) );
    /* time constant */
    *tc = ( t[peak] - t[trig] ) * sqrt( 1 - zSqr(*z) )/zPI;
  }
}

/* normalized time below which the derivative of the step response is computed by the series expansion */
#define DZ_IDENT_SOL_SERIES_MAX 0.1

/* unit step response of second-order-lag system with the shape parameter ( log(tc sqrt(1+4z^2)), log(z) ),
 * the first of which is close to log(tc) for a small z, and to the logarithm of the dominant time
 * constant 2 z tc for a large z, so that the two components are less coupled with each other.
 *
 * With T = t/tc, d = sqrt(|1-z^2|) and x = d T, the response s and its derivatives are
 *  s     = 1 - exp(-zT) ( cos x + z sin x / d )
 *  ds/dT = exp(-zT) sin x / d
 *  ds/dz =-exp(-zT) ( sin x - x cos x ) / d^3
 * for z<1, and those with the hyperbolic functions for z>1, where ( sin x - x cos x ) is replaced with
 * ( x cosh x - sinh x ). */
static double _dzIdentSOLResponse(double t, const zVec p, double ds[])
{
  double z, z2, tn, d, x, c, s, dz, e1, e2;

  z = exp( zVecElemNC(p,1) );
  z2 = 4 * z * z;
  tn = t * exp( -zVecElemNC(p,0) ) * sqrt( 1 + z2 );
  d = sqrt( fabs( ( 1 - z ) * ( 1 + z ) ) );
  x = d * tn;
  e1 = exp( -z * tn );
  if( z < 1 ){
    c = e1 * cos( x );
    s = zIsTiny( x ) ? e1 * tn : e1 * sin( x ) / d;
    dz = s - tn * c;
  } else{
    e2 = 0.5 * exp( -( z + d ) * tn );
    s = 0.5 * exp( -tn / ( z + d ) ); /* z - d = 1 / ( z + d ) */
    c = s + e2;
    s = zIsTiny( x ) ? e1 * tn : ( s - e2 ) / d;
    dz = tn * c - s;
  }
  if( x < DZ_IDENT_SOL_SERIES_MAX ){ /* to avoid cancellation */
    x *= z < 1 ? -x : x;
    dz = e1 * tn * tn * tn * ( 1.0/3 + x * ( 1.0/30 + x/840 ) );
  } else
    dz /= d * d;
  ds[0] = -tn * s;
  ds[1] = -z * dz + tn * s * z2 / ( 1 + z2 );
  return 1 - c - z * s;
}

/* identify second-order-lag system (time constant, damping coefficient and gain). */
bool dzIdentSOL(double t[], double r[], double y[], int n, int trig, double *tc, double *z, double *gain)
{
  _dzIdentLag ident;
  zVec p;
  bool ret;

  if( !( p = zVecAlloc( 2 ) ) ) return false;
  if( ( ret = _dzIdentLagSolve( &ident, t, r, y, n, trig, _dzIdentSOLResponse, p ) ) ){
    *z = exp( zVecElemNC(p,1) );
    *tc = exp( zVecElemNC(p,0) ) / sqrt( 1 + 4 * zSqr(*z) );
    *gain = ident.gain;
  }
  zVecFree( p );
  return ret;
}
