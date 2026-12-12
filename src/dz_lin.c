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
  lin->a = NULL;
  lin->b = lin->c = lin->x = NULL;
  lin->d = 0;
  lin->_ax = lin->_bu = NULL;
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
  zVecFree( lin->b );
  zVecFree( lin->c );
  zVecFree( lin->x );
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
bool dzLinAlloc(dzLin *lin, int dim)
{
  dzLinInit( lin );
  if( dim < 0 ){
    ZRUNERROR( DZ_ERR_LIN_NEGATIVEDIM, dim );
    return false;
  }
  if( dim == 0 ) return true; /* static gain */
  lin->a = zMatAllocSqr( dim );
  lin->b = zVecAlloc( dim );
  lin->c = zVecAlloc( dim );
  lin->d = 0;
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

/* check size consistency of a linear system. */
static bool _dzLinCheckSize(dzLin *lin)
{
  return zMatIsSqr( lin->a ) &&
         zMatColVecSizeEqual( lin->a, lin->b ) &&
         zMatRowVecSizeEqual( lin->a, lin->c ) ? true : false;
}

/* check if two linear systems are equal. */
bool dzLinEqual(const dzLin *lin1, const dzLin *lin2)
{
  if( !lin1->a || !lin2->a ) /* static gain */
    return !lin1->a && !lin2->a && zEqual( lin1->d, lin2->d, zTOL ) ? true : false;
  return zMatEqual( lin1->a, lin2->a, zTOL ) &&
         zVecEqual( lin1->b, lin2->b, zTOL ) &&
         zVecEqual( lin1->c, lin2->c, zTOL ) &&
         zEqual( lin1->d, lin2->d, zTOL );
}

/* update the inner state of linear system. */
void dzLinStateUpdate(dzLin *c, double input, double dt)
{
  if( dzLinDim(c) == 0 ) return;
  zVecMul( c->b, input, c->_bu );
  zODEUpdate( &c->_ode, 0, c->x, dt, c );
}

/* update the inner state of linear observer. */
void dzLinObsUpdate(dzLin *c, zVec k, double input, double error, double dt)
{
  if( dzLinDim(c) == 0 ) return;
  zVecMul( c->b, input, c->_bu );
  zVecCatDRC( c->_bu, -error, k );
  zODEUpdate( &c->_ode, 0, c->x, dt, c );
}

/* calculation of the output of linear system. */
double dzLinOutput(dzLin *c, double input)
{
  return ( dzLinDim(c) > 0 ? zVecInnerProd( c->c, c->x ) : 0 ) + c->d * input;
}

/* state feedback for linear system. */
double dzLinStateFeedback(dzLin *c, zVec ref, zVec f)
{
  if( dzLinDim(c) == 0 ) return 0;
  return ( ref ? zVecInnerProd(f,ref) : 0 ) - zVecInnerProd(f,c->x);
}

/* check if a state feedback stabilizes a linear system. */
bool dzLinStateFeedbackIsStable(const dzLin *c, const zVec f)
{
  zMat a;
  zCVec eigval;
  int i;
  bool ret = false;

  if( _dzLinIsZeroDim( c ) ) return false;
  if( !zVecSizeEqual( c->b, f ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return false;
  }
  a = zMatClone( c->a );
  eigval = zCVecAlloc( dzLinDim(c) );
  if( !a || !eigval ) goto TERMINATE;
  zMatSubDyadNC( a, c->b, f ); /* closed-loop matrix A - b f^T */
  if( !zMatEig( a, eigval, NULL, 0 ) ) goto TERMINATE; /* regarded as unstable */
  for( i=0; i<zCVecSizeNC(eigval); i++ )
    if( !( zCVecElemNC(eigval,i)->re < 0 ) ) goto TERMINATE;
  ret = true;
 TERMINATE:
  zMatFree( a );
  zCVecFree( eigval );
  return ret;
}

/* preparation for dzLinCtrlMat and dzLinObsMat. */
static bool _dzLinCOMatPrep(dzLin *c, zMat m, int size, zVec *v)
{
  if( _dzLinIsZeroDim( c ) ) return false;
  if( zMatRowSize(m) != zMatRowSize(c->a) ||
      zMatColSize(m) != zMatColSize(c->a) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  return ( *v = zVecAlloc( size ) ) ? true : false;
}

/* create controllable matrix. */
zMat dzLinCtrlMat(dzLin *c, zMat m)
{
  zVec v;
  int i = 0;

  if( !_dzLinCOMatPrep( c, m, zVecSize(c->b), &v ) )
    return NULL;
  zVecCopyNC( c->b, v );
  while( 1 ){
    zMatPutColNC( m, i, v );
    if( ++i >= zMatColSize(m) ) break;
    zMulMatVecDRC( c->a, v );
  }
  zVecFree( v );
  return m;
}

/* create observable matrix. */
zMat dzLinObsMat(dzLin *c, zMat m)
{
  zVec v;
  int i = 0;

  if( !_dzLinCOMatPrep( c, m, zVecSize(c->c), &v ) )
    return NULL;
  zVecCopyNC( c->c, v );
  while( 1 ){
    zMatPutRowNC( m, i, v );
    if( ++i >= zMatRowSize(m) ) break;
    zMulMatTVecDRC( c->a, v );
  }
  zVecFree( v );
  return m;
}

/* internal operation for dzLinIsCtrl and dzLinIsObs. */
static double _dzLinCODet(dzLin *c, zMat (*func)(dzLin*,zMat))
{
  zMat m;
  double amax, val;

  if( _dzLinIsZeroDim( c ) ) return 0;
  if( !( m = zMatAlloc( zMatRowSize(c->a), zMatColSize(c->a) ) ) ){
    ZALLOCERROR();
    return false;
  }
  func( c, m );
  amax = zDataAbsMax( zMatBuf(m), zMatRowSize(m) * zMatColSize(m), NULL );
  val = zMatDet(m) / pow( amax, dzLinDim(c)-1 );
  zMatFree( m );
  return val;
}

/* internal operation for dzLinIsCtrl and dzLinIsObs. */
static bool _dzLinIsCO(dzLin *c, zMat (*func)(dzLin*,zMat))
{
  return !zIsTiny( _dzLinCODet( c, func ) ) ? true : false;
}

/* value to check if the linear system is controllable. */
double dzLinCtrlDet(dzLin *c)
{
  return _dzLinCODet( c, dzLinCtrlMat );
}

/* check if the linear system is controllable. */
bool dzLinIsCtrl(dzLin *c)
{
  return _dzLinIsCO( c, dzLinCtrlMat );
}

/* value to check if the linear system is observable. */
double dzLinObsDet(dzLin *c)
{
  return _dzLinCODet( c, dzLinObsMat );
}

/* check if the linear system is observable. */
bool dzLinIsObs(dzLin *c)
{
  return _dzLinIsCO( c, dzLinObsMat );
}

/* transformation matrix of a linear system to controllable canonical form.
 * NOTE: t is in fact T^-1.
 */
zMat dzLinCtrlCanon(dzLin *c, zMat t)
{
  zMat uc, uc_inv;
  double *ap, *tp;
  int i;

  if( _dzLinIsZeroDim( c ) ) return NULL;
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

/* pole assignment for linear system control. */
zVec dzLinPoleAssign(dzLin *c, zVec pole, zVec f)
{
  zMat a, tmp, t;
  zPex eig = NULL;
  double *ap;
  int i, dim;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  a = zMatAllocSqr( dzLinDim(c) );
  tmp = zMatAllocSqr( dzLinDim(c) );
  t = zMatAllocSqr( dzLinDim(c) );
  if( !a || !tmp || !t ){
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
  if( !( eig = zPexExp( pole ) ) ){
    f = NULL;
    goto TERMINATE;
  }
  ap = zMatRowBuf( a, zMatRowSizeNC(a)-1 );
  dim = zPexDim(eig);
  for( i=0; i<dim; i++, ap++ )
    zVecSetElem( f, i, zPexCoeff(eig,i) + *ap );
  zMulMatTVecDRC( t, f );

 TERMINATE:
  zMatFreeAtOnce( 3, a, tmp, t );
  zPexFree( eig );
  return f;
}

/* creation of observerof linear system. */
zVec dzLinCreateObs(dzLin *c, zVec pole, zVec k)
{
  dzLin dual_sys;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  if( !dzLinAlloc( &dual_sys, dzLinDim(c) ) ) return NULL;
  zMatTNC( c->a, dual_sys.a );
  zVecCopyNC( c->c, dual_sys.b );
  k = dzLinPoleAssign( &dual_sys, pole, k );
  dzLinDestroy( &dual_sys );
  return k;
}

/* solve algebraic Riccati equation of a linear system. */
zMat dzLinRiccatiSolve(const dzLin *c, const zMat q, double r, zMat p)
{
  zMat g;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  if( !( g = zMatAllocSqr( dzLinDim(c) ) ) ) return NULL;
  if( zVecDyad( c->b, c->b, g ) ){ /* G = b b^T / r */
    zMatDivDRC( g, r );
    p = zRiccatiSolve( c->a, g, q, 0, 0, p ); /* the default tolerance */
  } else
    p = NULL;
  zMatFree( g );
  return p;
}

/* linear quadratic optimal regulator. */
zVec dzLinLQR(dzLin *c, zVec q, double r, zVec f)
{
  zMat _q, p;

  if( _dzLinIsZeroDim( c ) ) return NULL;
  _q = zMatAllocSqr( dzLinDim(c) );
  p = zMatAllocSqr( dzLinDim(c) );
  if( !_q || !p || !zMatDiag( _q, q ) || !dzLinRiccatiSolve( c, _q, r, p ) ||
      !zMulMatTVec( p, c->b, f ) ){ /* f = P b / r, where P is symmetric */
    f = NULL;
  } else
    zVecDivDRC( f, r );
  zMatFree( _q );
  zMatFree( p );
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
  if( !dzLinAlloc( lin, n+1 ) ){
    ZRUNERROR( DZ_ERR_LIN_UNCONVERTIBLE_TF );
    return NULL;
  }
  for( i=1; i<=n; i++ )
    zMatSetElem( lin->a, i-1, i, 1.0 );
  a = dzTFDenElem( tf, n+1 );
  for( i=0; i<=n; i++ )
    zMatSetElem( lin->a, n, i, -dzTFDenElem( tf, i ) / a );
  zVecSetElem( lin->b, n, 1.0 );
  for( i=0; i<=dzTFNumDim(tf); i++ ) /* dzTFNumDim(tf) <= n; the rest of c stays zero */
    zVecSetElem( lin->c, i, dzTFNumElem( tf, i ) / a );
  return lin;
}

static dzLin *_dzTF2LinObsCanon_tf(dzTF *tf, dzLin *lin)
{
  int i, n;
  double a;

  n = dzTFDenDim(tf) - 1;
  if( !dzLinAlloc( lin, n+1 ) ){
    ZRUNERROR( DZ_ERR_LIN_UNCONVERTIBLE_TF );
    return NULL;
  }
  for( i=1; i<=n; i++ )
    zMatSetElem( lin->a, i, i-1, 1.0 );
  a = dzTFDenElem( tf, n+1 );
  for( i=0; i<=n; i++ )
    zMatSetElem( lin->a, i, n, -dzTFDenElem( tf, i ) / a );
  for( i=0; i<=dzTFNumDim(tf); i++ ) /* dzTFNumDim(tf) <= n; the rest of b stays zero */
    zVecSetElem( lin->b, i, dzTFNumElem( tf, i ) / a );
  zVecSetElem( lin->c, n, 1.0 );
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
    goto TERMINATE;
  }
  org_num = dzTFNum(tf);
  dzTFSetNum( tf, new_num );
  tf2lin_tf( tf, lin );
  dzTFSetNum( tf, org_num );
  lin->d = zPexCoeff( q, 0 );
 TERMINATE:
  zPexFree( q );
  zPexFree( new_num );
  return lin;
}

static dzLin *_dzTF2LinCanon(dzTF *tf, dzLin *lin, dzLin *(*tf2lin_tf)(dzTF*,dzLin*))
{
  if( !dzTFIsProper( tf ) ) return NULL;
  if( dzTFDenDim(tf) == 0 ){ /* static gain */
    if( !dzLinAlloc( lin, 0 ) ) return NULL;
    lin->d = dzTFNumElem( tf, 0 ) / dzTFDenElem( tf, 0 );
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
  return ( ((dzLin*)obj)->b = zVecFromZTK( ztk ) ) ? obj : NULL;
}
static void *_dzLinCFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return ( ((dzLin*)obj)->c = zVecFromZTK( ztk ) ) ? obj : NULL;
}
static void *_dzLinDFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((dzLin*)obj)->d = ZTKDouble(ztk);
  return obj;
}

static bool _dzLinAFPrintZTK(FILE *fp, int i, const void *prp){
  if( !((dzLin*)prp)->a ) return false;
  zMatFPrint( fp, ((dzLin*)prp)->a );
  return true;
}
static bool _dzLinBFPrintZTK(FILE *fp, int i, const void *prp){
  if( !((dzLin*)prp)->b ) return false;
  zVecFPrint( fp, ((dzLin*)prp)->b );
  return true;
}
static bool _dzLinCFPrintZTK(FILE *fp, int i, const void *prp){
  if( !((dzLin*)prp)->c ) return false;
  zVecFPrint( fp, ((dzLin*)prp)->c );
  return true;
}
static bool _dzLinDFPrintZTK(FILE *fp, int i, const void *prp){
  fprintf( fp, "%.10g\n", ((dzLin*)prp)->d );
  return true;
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
  if( !_ZTKEvalKey( lin, NULL, ztk, __ztk_prp_dzlin ) ){
    dzLinDestroy( lin );
    return NULL;
  }
  if( !lin->a && !lin->b && !lin->c ) return lin; /* static gain */
  if( !lin->a || !lin->b || !lin->c ){
    dzLinDestroy( lin );
    return NULL;
  }
  if( !_dzLinCheckSize( lin ) ){
    ZRUNERROR( DZ_ERR_LIN_SIZMIS );
    dzLinDestroy( lin );
    return NULL;
  }
  if( !( lin->x = zVecAlloc( zVecSize(lin->c) ) ) ||
      !_dzLinAllocODE( lin ) ){
    dzLinDestroy( lin );
    return NULL;
  }
  return lin;
}

void dzLinFPrintZTK(FILE *fp, const dzLin *lin)
{
  _ZTKPrpKeyFPrint( fp, lin, __ztk_prp_dzlin );
}
