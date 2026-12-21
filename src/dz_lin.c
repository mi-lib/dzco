/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_lin - linear system
 */

#include <dzco/dz_lin.h>

/* compute state velocity. */
static zVec __dz_lin_state_dif(double t, zVec x, void *sys, zVec dx)
{
  dzLin *lin;

  lin = (dzLin *)sys;
  zMulMatVec( lin->a, x, lin->_ax );
  return zVecAdd( lin->_ax, lin->_bu, dx );
}

/* initialize a linear system. */
dzLin *dzLinInit(dzLin *lin)
{
  lin->a = lin->b = lin->c = lin->d = NULL;
  lin->x = NULL;
  lin->_ax = lin->_bu = lin->_u = NULL;
  zODEInit( &lin->_ode );
  return lin;
}

/* destroy internal working space of a linear system. */
static void _dzLinDestroyODE(dzLin *lin)
{
  zVecFree( lin->_ax );
  zVecFree( lin->_bu );
  zODEDestroy( &lin->_ode );
}

/* destroy general linear system. */
void dzLinDestroy(dzLin *lin)
{
  zMatFree( lin->a );
  zMatFree( lin->b );
  zMatFree( lin->c );
  zMatFree( lin->d );
  zVecFree( lin->x );
  zVecFree( lin->_u );
  _dzLinDestroyODE( lin );
  dzLinInit( lin );
}

/* allocate internal working space of a linear system. */
static bool _dzLinAllocODE(dzLin *lin)
{
  int dim;

  dim = dzLinDim( lin );
  lin->_ax = zVecAlloc( dim );
  lin->_bu = zVecAlloc( dim );
  zODEAssign( &lin->_ode, RKG, NULL, NULL ); /* Runge-Kutta-Gill's method */
  if( !lin->_ax || !lin->_bu ||
      !zODECreate( &lin->_ode, dim, 0, __dz_lin_state_dif ) ){
    _dzLinDestroyODE( lin );
    return false;
  }
  return true;
}

/* allocate working space of a linear system. */
bool dzLinAlloc(dzLin *lin, int dim, int insize, int outsize)
{
  dzLinInit( lin );
  if( dim < 0 ){
    ZRUNERROR( DZ_ERR_LIN_NEGATIVEDIM, dim );
    return false;
  }
  if( insize <= 0 || outsize <= 0 ){
    ZRUNERROR( DZ_ERR_LIN_INVALID_IOSIZE, insize, outsize );
    return false;
  }
  if( !( lin->d = zMatAlloc( outsize, insize ) ) || !( lin->_u = zVecAlloc( insize ) ) ){
    dzLinDestroy( lin );
    return false;
  }
  if( dim == 0 ) return true; /* static gain */
  lin->a = zMatAllocSqr( dim );
  lin->b = zMatAlloc( dim, insize );
  lin->c = zMatAlloc( outsize, dim );
  lin->x = zVecAlloc( dim );
  if( !lin->a || !lin->b || !lin->c || !lin->x || !_dzLinAllocODE( lin ) ){
    dzLinDestroy( lin );
    return false;
  }
  return true;
}

/* check if a linear system is zero-dimensional. */
static bool _dzLinIsZeroDim(const dzLin *lin)
{
  if( dzLinDim(lin) > 0 ) return false;
  ZRUNERROR( DZ_ERR_LIN_ZERODIM );
  return true;
}

/* check if a linear system is single-input. */
static bool _dzLinIsSingleInput(const dzLin *lin)
{
  if( dzLinInputSize(lin) == 1 ) return true;
  ZRUNERROR( DZ_ERR_LIN_NOT_SINGLEINPUT );
  return false;
}

/* check if a linear system is single-output. */
static bool _dzLinIsSingleOutput(const dzLin *lin)
{
  if( dzLinOutputSize(lin) == 1 ) return true;
  ZRUNERROR( DZ_ERR_LIN_NOT_SINGLEOUTPUT );
  return false;
}

/* check size consistency of a linear system. */
static bool _dzLinCheckSize(const dzLin *lin)
{
  return zMatRowSizeNC(lin->a) > 0 && zMatIsSqr( lin->a ) &&
         zMatColSizeNC(lin->b) > 0 && zMatRowSizeEqual( lin->a, lin->b ) &&
         zMatRowSizeNC(lin->c) > 0 && zMatColSizeEqual( lin->a, lin->c ) &&
         zMatRowSizeEqual( lin->c, lin->d ) && zMatColSizeEqual( lin->b, lin->d ) ? true : false;
}

/* check if two linear systems are equal. */
bool dzLinEqual(const dzLin *lin1, const dzLin *lin2)
{
  if( !lin1->d || !lin2->d ) /* empty instances */
    return !lin1->d && !lin2->d ? true : false;
  if( !zMatEqual( lin1->d, lin2->d, zTOL ) ) return false;
  if( !lin1->a || !lin2->a ) /* static gain */
    return !lin1->a && !lin2->a ? true : false;
  return zMatEqual( lin1->a, lin2->a, zTOL ) &&
         zMatEqual( lin1->b, lin2->b, zTOL ) &&
         zMatEqual( lin1->c, lin2->c, zTOL ) ? true : false;
}

/* update the inner state of linear system. */
void dzLinStateUpdate(dzLin *c, const zVec input, double dt)
{
  if( dzLinDim(c) == 0 ) return;
  zMulMatVecNC( c->b, input, c->_bu );
  zODEUpdate( &c->_ode, 0, c->x, dt, c );
}

/* update the inner state of linear observer. */
void dzLinObsUpdate(dzLin *c, const zMat k, const zVec input, const zVec error, double dt)
{
  if( dzLinDim(c) == 0 ) return;
  zMulMatVecNC( c->b, input, c->_bu );
  zMulMatVecNC( k, error, c->_ax ); /* _ax is used as a temporary vector here */
  zVecSubDRC( c->_bu, c->_ax );
  zODEUpdate( &c->_ode, 0, c->x, dt, c );
}

/* calculation of the output of linear system. */
zVec dzLinOutput(const dzLin *c, const zVec input, zVec output)
{
  int i;
  double y;

  for( i=0; i<dzLinOutputSize(c); i++ ){
    y = zRawVecInnerProd( zMatRowBufNC(c->d,i), zVecBufNC(input), dzLinInputSize(c) );
    if( dzLinDim(c) > 0 )
      y += zRawVecInnerProd( zMatRowBufNC(c->c,i), zVecBufNC(c->x), dzLinDim(c) );
    zVecSetElemNC( output, i, y );
  }
  return output;
}

/* state feedback for linear system. */
zVec dzLinStateFeedback(const dzLin *c, const zVec ref, const zMat f, zVec input)
{
  int i, j;
  double u;

  if( dzLinDim(c) == 0 ) return zVecZero( input );
  for( i=0; i<zVecSizeNC(input); i++ ){
    for( u=0, j=0; j<dzLinDim(c); j++ )
      u += zMatElemNC(f,i,j) * ( ( ref ? zVecElemNC(ref,j) : 0 ) - zVecElemNC(c->x,j) );
    zVecSetElemNC( input, i, u );
  }
  return input;
}

/* check if a state feedback stabilizes a linear system. */
bool dzLinStateFeedbackIsStable(const dzLin *c, const zMat f)
{
  zMat a, bf;
  zCVec eigval;
  int i;
  bool ret = false;

  if( _dzLinIsZeroDim( c ) ) return false;
  if( zMatRowSizeNC(f) != dzLinInputSize(c) || zMatColSizeNC(f) != dzLinDim(c) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  a = zMatClone( c->a );
  bf = zMatAllocSqr( dzLinDim(c) );
  eigval = zCVecAlloc( dzLinDim(c) );
  if( !a || !bf || !eigval ) goto TERMINATE;
  zMulMatMatNC( c->b, f, bf );
  zMatSubNCDRC( a, bf ); /* closed-loop matrix A - B F */
  if( !zMatEig( a, eigval, NULL, 0 ) ) goto TERMINATE; /* regarded as unstable */
  for( i=0; i<zCVecSizeNC(eigval); i++ )
    if( !( zCVecElemNC(eigval,i)->re < 0 ) ) goto TERMINATE;
  ret = true;
 TERMINATE:
  zMatFree( a );
  zMatFree( bf );
  zCVecFree( eigval );
  return ret;
}

/* preparation for dzLinCtrlMat and dzLinObsMat. */
static bool _dzLinCOMatPrep(const dzLin *c, zMat m, int rowsize, int colsize, zVec *v)
{
  if( _dzLinIsZeroDim( c ) ) return false;
  if( zMatRowSizeNC(m) != rowsize || zMatColSizeNC(m) != colsize ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  return ( *v = zVecAlloc( dzLinDim(c) ) ) ? true : false;
}

/* create controllability matrix. */
zMat dzLinCtrlMat(const dzLin *c, zMat m)
{
  zVec v;
  int i, j, n, nu;

  n = dzLinDim(c);
  nu = dzLinInputSize(c);
  if( !_dzLinCOMatPrep( c, m, n, n*nu, &v ) ) return NULL;
  for( j=0; j<nu; j++ ){
    zMatGetColNC( c->b, j, v );
    for( i=0; ; ){
      zMatPutColNC( m, i*nu+j, v );
      if( ++i >= n ) break;
      zMulMatVecDRC( c->a, v );
    }
  }
  zVecFree( v );
  return m;
}

/* create observability matrix. */
zMat dzLinObsMat(const dzLin *c, zMat m)
{
  zVec v;
  int i, j, n, ny;

  n = dzLinDim(c);
  ny = dzLinOutputSize(c);
  if( !_dzLinCOMatPrep( c, m, n*ny, n, &v ) ) return NULL;
  for( j=0; j<ny; j++ ){
    zMatGetRowNC( c->c, j, v );
    for( i=0; ; ){
      zMatPutRowNC( m, i*ny+j, v );
      if( ++i >= n ) break;
      zMulMatTVecDRC( c->a, v );
    }
  }
  zVecFree( v );
  return m;
}

/* determinant of the controllability or observability matrix of a single-input or single-output
 * linear system normalized by the maximum absolute value of the components. */
static double _dzLinCODet(const dzLin *c, zMat (*func)(const dzLin*,zMat))
{
  zMat m;
  double amax, val;

  if( !( m = zMatAllocSqr( dzLinDim(c) ) ) ) return 0;
  if( !func( c, m ) ){
    zMatFree( m );
    return 0;
  }
  amax = zDataAbsMax( zMatBuf(m), zMatRowSize(m) * zMatColSize(m), NULL );
  val = zMatDet(m) / pow( amax, dzLinDim(c)-1 );
  zMatFree( m );
  return val;
}

/* value to check if a single-input linear system is controllable. */
double dzLinCtrlDet(const dzLin *c)
{
  if( _dzLinIsZeroDim( c ) || !_dzLinIsSingleInput( c ) ) return 0;
  return _dzLinCODet( c, dzLinCtrlMat );
}

/* value to check if a single-output linear system is observable. */
double dzLinObsDet(const dzLin *c)
{
  if( _dzLinIsZeroDim( c ) || !_dzLinIsSingleOutput( c ) ) return 0;
  return _dzLinCODet( c, dzLinObsMat );
}

/* check if the controllability or observability matrix of a linear system has full rank. */
static bool _dzLinIsCO(const dzLin *c, int rowsize, int colsize, zMat (*func)(const dzLin*,zMat))
{
  zMat m, l = NULL, q = NULL;
  zIndex index = NULL;
  bool ret = false;

  if( _dzLinIsZeroDim( c ) ) return false;
  if( !( m = zMatAlloc( rowsize, colsize ) ) ) return false;
  if( func( c, m ) ) /* the rank is -1 if it fails to allocate memory */
    ret = zMatDecompLQAlloc( m, &l, &q, &index ) == dzLinDim(c) ? true : false;
  zMatFree( m );
  zMatFree( l );
  zMatFree( q );
  zIndexFree( index );
  return ret;
}

/* check if the linear system is controllable. */
bool dzLinIsCtrl(const dzLin *c)
{
  return _dzLinIsCO( c, dzLinDim(c), dzLinDim(c)*dzLinInputSize(c), dzLinCtrlMat );
}

/* check if the linear system is observable. */
bool dzLinIsObs(const dzLin *c)
{
  return _dzLinIsCO( c, dzLinDim(c)*dzLinOutputSize(c), dzLinDim(c), dzLinObsMat );
}

/* transformation matrix of a single-input linear system to controllable canonical form.
 * NOTE: t is in fact T^-1.
 */
zMat dzLinCtrlCanon(const dzLin *c, zMat t)
{
  zMat uc, uc_inv;
  double *ap, *tp;
  int i;

  if( _dzLinIsZeroDim( c ) || !_dzLinIsSingleInput( c ) ) return NULL;
  uc = zMatAllocSqr( dzLinDim(c) );
  uc_inv = zMatAllocSqr( dzLinDim(c) );
  if( !uc || !uc_inv ){
    t = NULL;
    goto TERMINATE;
  }
  dzLinCtrlMat( c, uc );
  if( !zMatInv( uc, uc_inv ) ){
    ZRUNERROR( DZ_ERR_LIN_UNCTRL );
    t = NULL;
    goto TERMINATE;
  }
  ap = zMatBufNC( c->a );
  tp = zMatBufNC( t );
  zRawMatGetRow( zMatBufNC(uc_inv), zMatColCapacity(uc_inv), zMatRowSizeNC(t), zMatColSizeNC(t), zMatRowSizeNC(t)-1, tp );
  for( i=1; i<zMatRowSizeNC(t); i++, tp+=zMatColCapacity(t) )
    zRawMulMatTVec( ap, zMatColCapacity(c->a), tp, zMatRowSizeNC(t), zMatColSizeNC(t), tp+zMatColCapacity(t) );

 TERMINATE:
  zMatFree( uc );
  zMatFree( uc_inv );
  return t;
}

/* pole assignment for single-input linear system control. */
zMat dzLinPoleAssign(const dzLin *c, const zVec pole, zMat f)
{
  zMat a, tmp, t;
  zVec fv;
  zPex eig = NULL;
  double *ap;
  int i, dim;

  if( _dzLinIsZeroDim( c ) || !_dzLinIsSingleInput( c ) ) return NULL;
  if( zMatRowSizeNC(f) != 1 || zMatColSizeNC(f) != dzLinDim(c) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  a = zMatAllocSqr( dzLinDim(c) );
  tmp = zMatAllocSqr( dzLinDim(c) );
  t = zMatAllocSqr( dzLinDim(c) );
  fv = zVecAlloc( dzLinDim(c) );
  if( !a || !tmp || !t || !fv ){
    f = NULL;
    goto TERMINATE;
  }
  if( !dzLinCtrlCanon( c, t ) ){
    ZRUNERROR( DZ_ERR_LIN_UNASSIGNABLE_POLE );
    f = NULL;
    goto TERMINATE;
  }

  zMulMatInvMat( c->a, t, tmp );
  zMulMatMat( t, tmp, a );
  if( !( eig = zPexExpand( pole ) ) ){
    f = NULL;
    goto TERMINATE;
  }
  ap = zMatRowBuf( a, zMatRowSizeNC(a)-1 );
  dim = zPexDim(eig);
  for( i=0; i<dim; i++, ap++ )
    zVecSetElem( fv, i, zPexCoeff(eig,i) + *ap );
  zMulMatTVecDRC( t, fv );
  zMatPutRowNC( f, 0, fv );

 TERMINATE:
  zMatFreeAtOnce( 3, a, tmp, t );
  zVecFree( fv );
  zPexFree( eig );
  return f;
}

/* creation of observer of single-output linear system. */
zMat dzLinCreateObs(const dzLin *c, const zVec pole, zMat k)
{
  dzLin dual_sys;
  zMat f;

  if( _dzLinIsZeroDim( c ) || !_dzLinIsSingleOutput( c ) ) return NULL;
  if( zMatRowSizeNC(k) != dzLinDim(c) || zMatColSizeNC(k) != 1 ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  if( !( f = zMatAlloc( 1, dzLinDim(c) ) ) ) return NULL;
  if( !dzLinAlloc( &dual_sys, dzLinDim(c), 1, 1 ) ){
    zMatFree( f );
    return NULL;
  }
  zMatTNC( c->a, dual_sys.a );
  zMatTNC( c->c, dual_sys.b );
  if( dzLinPoleAssign( &dual_sys, pole, f ) )
    zMatTNC( f, k );
  else
    k = NULL;
  dzLinDestroy( &dual_sys );
  zMatFree( f );
  return k;
}

/* solve algebraic Riccati equation of a linear system. */
zMat dzLinRiccatiSolve(const dzLin *c, const zMat q, const zMat r, zMat p)
{
  zMat bt, rib, g;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  bt = zMatAlloc( dzLinInputSize(c), dzLinDim(c) );
  rib = zMatAlloc( dzLinInputSize(c), dzLinDim(c) );
  g = zMatAllocSqr( dzLinDim(c) );
  if( !bt || !rib || !g ||
      !zMulInvMatMat( r, zMatTNC( c->b, bt ), rib ) || /* R^-1 B^T */
      !zMulMatMat( c->b, rib, g ) ) /* G = B R^-1 B^T */
    p = NULL;
  else
    p = zRiccatiSolve( c->a, g, q, 0, 0, p ); /* the default tolerance */
  zMatFreeAtOnce( 3, bt, rib, g );
  return p;
}

/* linear quadratic optimal regulator. */
zMat dzLinLQR(const dzLin *c, const zVec q, const zVec r, zMat f)
{
  zMat _q, _r, p;
  int i;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  _q = zMatAllocSqr( dzLinDim(c) );
  _r = zMatAllocSqr( dzLinInputSize(c) );
  p = zMatAllocSqr( dzLinDim(c) );
  if( !_q || !_r || !p || !zMatDiag( _q, q ) || !zMatDiag( _r, r ) ||
      !dzLinRiccatiSolve( c, _q, _r, p ) ||
      !zMulMatTMat( c->b, p, f ) ){ /* B^T P */
    f = NULL;
  } else
    for( i=0; i<zMatRowSizeNC(f); i++ ) /* R^-1 B^T P */
      zRawVecDivDRC( zMatRowBufNC(f,i), zVecElemNC(r,i), zMatColSizeNC(f) );
  zMatFreeAtOnce( 3, _q, _r, p );
  return f;
}

/* conversion from polynomial transfer function to linear system
 * in controllable / observable canonical form.
 */
static dzLin *_dzTF2LinCtrlCanon_tf(dzTF *tf, dzLin *lin)
{
  int i, n;
  double a;

  n = dzTFDenDim(tf) - 1;
  if( !dzLinAlloc( lin, n+1, 1, 1 ) ){
    ZRUNERROR( DZ_ERR_LIN_UNCONVERTIBLE_TF );
    return NULL;
  }
  for( i=1; i<=n; i++ )
    zMatSetElemNC( lin->a, i-1, i, 1.0 );
  a = dzTFDenElem( tf, n+1 );
  for( i=0; i<=n; i++ )
    zMatSetElemNC( lin->a, n, i, -dzTFDenElem( tf, i ) / a );
  zMatSetElemNC( lin->b, n, 0, 1.0 );
  for( i=0; i<=dzTFNumDim(tf); i++ ) /* dzTFNumDim(tf) <= n; the rest of c stays zero */
    zMatSetElemNC( lin->c, 0, i, dzTFNumElem( tf, i ) / a );
  return lin;
}

static dzLin *_dzTF2LinObsCanon_tf(dzTF *tf, dzLin *lin)
{
  int i, n;
  double a;

  n = dzTFDenDim(tf) - 1;
  if( !dzLinAlloc( lin, n+1, 1, 1 ) ){
    ZRUNERROR( DZ_ERR_LIN_UNCONVERTIBLE_TF );
    return NULL;
  }
  for( i=1; i<=n; i++ )
    zMatSetElemNC( lin->a, i, i-1, 1.0 );
  a = dzTFDenElem( tf, n+1 );
  for( i=0; i<=n; i++ )
    zMatSetElemNC( lin->a, i, n, -dzTFDenElem( tf, i ) / a );
  for( i=0; i<=dzTFNumDim(tf); i++ ) /* dzTFNumDim(tf) <= n; the rest of b stays zero */
    zMatSetElemNC( lin->b, i, 0, dzTFNumElem( tf, i ) / a );
  zMatSetElemNC( lin->c, 0, n, 1.0 );
  return lin;
}

static dzLin *_dzTF2LinCanon_non_tf(dzTF *tf, dzLin *lin, dzLin *(*tf2lin_tf)(dzTF*,dzLin*))
{
  zPex q, org_num, new_num;

  if( !zPexDiv( dzTFNum(tf), dzTFDen(tf), &q, &new_num ) ){
    ZALLOCERROR();
    lin = NULL;
    goto TERMINATE;
  }
  if( zPexDim(q) != 0 ){
    ZRUNERROR( DZ_ERR_TF_INVALID_DEN );
    zPexFPrint( stderr, dzTFDen(tf) );
    lin = NULL;
    goto TERMINATE;
  }
  org_num = dzTFNum(tf);
  dzTFSetNum( tf, new_num );
  lin = tf2lin_tf( tf, lin );
  dzTFSetNum( tf, org_num );
  if( lin ) zMatSetElemNC( lin->d, 0, 0, zPexCoeff( q, 0 ) );
 TERMINATE:
  zPexFree( q );
  zPexFree( new_num );
  return lin;
}

static dzLin *_dzTF2LinCanon(dzTF *tf, dzLin *lin, dzLin *(*tf2lin_tf)(dzTF*,dzLin*))
{
  if( !dzTFIsProper( tf ) ) return NULL;
  if( dzTFDenDim(tf) == 0 ){ /* static gain */
    if( !dzLinAlloc( lin, 0, 1, 1 ) ) return NULL;
    zMatSetElemNC( lin->d, 0, 0, dzTFNumElem( tf, 0 ) / dzTFDenElem( tf, 0 ) );
    return lin;
  }
  if( dzTFDenDim(tf) == dzTFNumDim(tf) ) /* not-strictly-proper case */
    return _dzTF2LinCanon_non_tf( tf, lin, tf2lin_tf );
  return tf2lin_tf( tf, lin );
}

dzLin *dzTF2LinCtrlCanon(dzTF *tf, dzLin *lin){
  return _dzTF2LinCanon( tf, lin, _dzTF2LinCtrlCanon_tf );
}

dzLin *dzTF2LinObsCanon(dzTF *tf, dzLin *lin){
  return _dzTF2LinCanon( tf, lin, _dzTF2LinObsCanon_tf );
}

/* ZTK */

static void *_dzLinAFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return ( ((dzLin*)obj)->a = zMatFromZTK( ztk ) ) ? obj : NULL;
}
static void *_dzLinBFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return ( ((dzLin*)obj)->b = zMatFromZTK( ztk ) ) ? obj : NULL;
}
static void *_dzLinCFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return ( ((dzLin*)obj)->c = zMatFromZTK( ztk ) ) ? obj : NULL;
}
static void *_dzLinDFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return ( ((dzLin*)obj)->d = zMatFromZTK( ztk ) ) ? obj : NULL;
}

static bool _dzLinMatFPrintZTK(FILE *fp, const zMat m){
  if( !m ) return false;
  zMatFPrint( fp, m );
  return true;
}
static bool _dzLinAFPrintZTK(FILE *fp, int i, const void *prp){
  return _dzLinMatFPrintZTK( fp, ((dzLin*)prp)->a );
}
static bool _dzLinBFPrintZTK(FILE *fp, int i, const void *prp){
  return _dzLinMatFPrintZTK( fp, ((dzLin*)prp)->b );
}
static bool _dzLinCFPrintZTK(FILE *fp, int i, const void *prp){
  return _dzLinMatFPrintZTK( fp, ((dzLin*)prp)->c );
}
static bool _dzLinDFPrintZTK(FILE *fp, int i, const void *prp){
  return _dzLinMatFPrintZTK( fp, ((dzLin*)prp)->d );
}

static const ZTKPrp __ztk_prp_dzlin[] = {
  { ZTK_KEY_DZCO_LIN_A, 1, _dzLinAFromZTK, _dzLinAFPrintZTK },
  { ZTK_KEY_DZCO_LIN_B, 1, _dzLinBFromZTK, _dzLinBFPrintZTK },
  { ZTK_KEY_DZCO_LIN_C, 1, _dzLinCFromZTK, _dzLinCFPrintZTK },
  { ZTK_KEY_DZCO_LIN_D, 1, _dzLinDFromZTK, _dzLinDFPrintZTK },
};

dzLin *dzLinFromZTK(dzLin *lin, ZTK *ztk)
{
  dzLinInit( lin );
  if( !_ZTKEvalKey( lin, NULL, ztk, __ztk_prp_dzlin ) ) goto FAILURE;
  if( !lin->a && !lin->b && !lin->c ){ /* static gain */
    if( !lin->d ){
      ZRUNERROR( DZ_ERR_LIN_LACKMAT );
      goto FAILURE;
    }
    if( zMatRowSizeNC(lin->d) <= 0 || zMatColSizeNC(lin->d) <= 0 ){
      ZRUNERROR( DZ_ERR_LIN_INVALID_IOSIZE, zMatColSizeNC(lin->d), zMatRowSizeNC(lin->d) );
      goto FAILURE;
    }
    if( !( lin->_u = zVecAlloc( dzLinInputSize(lin) ) ) ) goto FAILURE;
    return lin;
  }
  if( !lin->a || !lin->b || !lin->c ){
    ZRUNERROR( DZ_ERR_LIN_LACKMAT );
    goto FAILURE;
  }
  if( !lin->d && !( lin->d = zMatAlloc( zMatRowSizeNC(lin->c), zMatColSizeNC(lin->b) ) ) )
    goto FAILURE;
  if( !_dzLinCheckSize( lin ) ){
    ZRUNERROR( DZ_ERR_LIN_SIZMIS );
    goto FAILURE;
  }
  if( !( lin->x = zVecAlloc( zMatRowSizeNC(lin->a) ) ) ||
      !( lin->_u = zVecAlloc( dzLinInputSize(lin) ) ) ||
      !_dzLinAllocODE( lin ) ) goto FAILURE;
  return lin;

 FAILURE:
  dzLinDestroy( lin );
  return NULL;
}

void dzLinFPrintZTK(FILE *fp, const dzLin *lin)
{
  _ZTKPrpKeyFPrint( fp, lin, __ztk_prp_dzlin );
}
