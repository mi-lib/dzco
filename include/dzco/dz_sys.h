/* DZco - digital control library
 * Copyright (C) 2000 Tomomichi Sugihara (Zhidao)
 *
 * dz_sys - system class.
 */

#ifndef __DZ_SYS_H__
#define __DZ_SYS_H__

#include <dzco/dz_misc.h>

/*! \struct dzSysPort
 */
ZDECL_STRUCT( dzSys );

ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzSysPort ){
  dzSys *sp;
  int port;
  double *vp;
};

/*! \struct dzSysPortArray
 */
ZEDA_DEF_ARRAY_CLASS( dzSysPortArray, dzSysPort );

/*! \struct dzSysCom
 */
ZDEF_STRUCT( __DZCO_CLASS_EXPORT, dzSysCom ){
  const char *typestr;
  void (* _destroy)(dzSys*);
  void (* _refresh)(dzSys*);
  zVec (* _update)(dzSys*, double);
  dzSys *(* _fromZTK)(dzSys*, ZTK*);
  void (* _fprintZTK)(FILE *fp, const dzSys*);
};

/*! \struct dzSys
 */
ZDEF_DECLED_STRUCT( __DZCO_CLASS_EXPORT, dzSys ){
  Z_NAMED_CLASS;
  dzSysPortArray input;
  zVec output;
  void *prp; /* utility for inheritance class of dzSys */
  dzSysCom *com; /* methods */
};

__BEGIN_DECLS

#define dzSysInput(s)         ( &(s)->input )
#define dzSysOutput(s)        ( (s)->output )

#define dzSysInputNum(s)      zArraySize( dzSysInput(s) )
#define dzSysOutputNum(s)     zVecSizeNC( dzSysOutput(s) )

#define dzSysAllocInput(s,n)  zArrayAlloc( dzSysInput(s), dzSysPort, n )
#define dzSysAllocOutput(s,n) ( dzSysOutput(s) = zVecAlloc(n) )

#define dzSysInputElem(s,i)   zArrayElem( dzSysInput(s), i )
#define dzSysInputPtr(s,i)    ( dzSysInputElem(s,i)->vp )
#define dzSysInputVal(s,i)    ( dzSysInputPtr(s,i) ? *dzSysInputPtr(s,i) : 0 )
#define dzSysOutputVal(s,i)   zVecElemNC( dzSysOutput(s), i )

#define dzSysInit(s) do{\
  zNameSet( s, NULL );\
  zArrayInit( dzSysInput(s) );\
  dzSysOutput(s) = NULL;\
  (s)->prp = NULL;\
  (s)->com = NULL;\
} while(0)

/* default destroying method */
__DZCO_EXPORT void dzSysDefaultDestroy(dzSys *sys);

/* default refreshing method */
__DZCO_EXPORT void dzSysDefaultRefresh(dzSys *sys);

/*! \brief destroy, refresh and update dynamical systems.
 *
 * dzSys class instance \a c is created by a particular
 * constructor function. Though the implementation of
 * constructor depends on the function of the system, it
 * commonly assigns the destructor, refresher and updater.
 * These methods are called by dzSysDestroy(),
 * dzSysRefresh() and dzSysUpdate(), respectively.
 *
 * dzSysDestroy() destroys the internal work space of \a c.
 *
 * dzSysRefresh() refreshes the internally memorized values
 * of \a c, if necessary.
 *
 * dzSysUpdate() updates the output of \a c in accordance
 * with its dynamics.
 * \return
 * dzSysUpdate() returns the output value of \a c updated.
 *
 * dzSysDestroy() and dzSysRefresh() return no value.
 */
#define dzSysDestroy(s)  (s)->com->_destroy( s )
#define dzSysRefresh(s)  (s)->com->_refresh( s )
#define dzSysUpdate(s,h) (s)->com->_update( s, h )

/*! \brief connect dynamical systems.
 *
 * dzSysConnect() connects the system \a c1 to the other
 * \a c2 as inputs.
 *
 * dzSysChain() connects multiple systems. \a n is the
 * number of the systems to be chained.
 *  Example:
 *   dzSysChain( 4, &c1, &c2, &c3, &c4 );
 * is equivalent to the following calls.
 *   dzSysConnect( &c1, &c2 );
 *   dzSysConnect( &c2, &c3 );
 *   dzSysConnect( &c3, &c4 );
 * \return
 * dzSysConnect() and dzSysChain() return the true value if
 * they succeed to connect the specified systems. Otherwise,
 * the false value is returned.
 */
__DZCO_EXPORT bool dzSysConnect(dzSys *s1, int p1, dzSys *s2, int p2);
__DZCO_EXPORT void dzSysChain(int n, ...);

/* ZTK */

#define ZTK_TAG_DZCO_SYS                  "dzco::sys"
#define ZTK_TAG_DZCO_SYS_CONNECT          "dzco::sys::connect"

#define ZTK_KEY_DZCO_SYS_NAME             "name"
#define ZTK_KEY_DZCO_SYS_TYPE             "type"
#define ZTK_KEY_DZCO_SYS_INPUTNUM         "in"
#define ZTK_KEY_DZCO_SYS_TIMECONSTANT     "timeconstant"
#define ZTK_KEY_DZCO_SYS_T1               "t1"
#define ZTK_KEY_DZCO_SYS_T2               "t2"
#define ZTK_KEY_DZCO_SYS_GAIN             "gain"
#define ZTK_KEY_DZCO_SYS_PGAIN            "pgain"
#define ZTK_KEY_DZCO_SYS_IGAIN            "igain"
#define ZTK_KEY_DZCO_SYS_DGAIN            "dgain"
#define ZTK_KEY_DZCO_SYS_DAMPING          "damping"
#define ZTK_KEY_DZCO_SYS_BASE             "base"
#define ZTK_KEY_DZCO_SYS_QPD_EPS          "eps"
#define ZTK_KEY_DZCO_SYS_LIMIT_MIN        "min"
#define ZTK_KEY_DZCO_SYS_LIMIT_MAX        "max"
#define ZTK_KEY_DZCO_SYS_CUTOFFFREQ       "cutofffrequency"
#define ZTK_KEY_DZCO_SYS_FORGETTINGFACTOR "forgettingfactor"
#define ZTK_KEY_DZCO_SYS_DIM              "dim"

/*! \brief read a system from the current position of a ZTK file.
 *
 * dzSysFromZTK() creates a system \a sys of the type specified in \a ztk. If it fails, \a sys is left
 * initialized, and the null pointer is returned. Otherwise, \a sys is returned.
 */
__DZCO_EXPORT void *dzSysFromZTK(dzSys *sys, ZTK *ztk);

__DZCO_EXPORT void dzSysFPrintZTK(FILE *fp, const dzSys *sys);

__END_DECLS

/*! \struct dzSysArray
 */
ZEDA_DEF_ARRAY_CLASS( dzSysArray, dzSys );

__BEGIN_DECLS

/*! \brief allocate an array of systems. */
__DZCO_EXPORT dzSysArray *dzSysArrayAlloc(dzSysArray *arr, int size);

/*! \brief destroy an array of systems. */
__DZCO_EXPORT void dzSysArrayDestroy(dzSysArray *arr);

/*! \brief find a system from array by name. */
__DZCO_EXPORT dzSys *dzSysArrayNameFind(dzSysArray *arr, const char *name);

/*! \brief update all systems of an array. */
__DZCO_EXPORT void dzSysArrayUpdate(dzSysArray *arr, double dt);

/*! \brief read the current position of a ZTK file and create an array of systems.
 *
 * dzSysArrayFromZTK() reads systems and their connections from \a ztk, and creates an array \a sarray.
 * If it fails to read any of the systems or connections, it destroys all the systems already created,
 * leaves \a sarray empty, and returns the null pointer. Otherwise, it returns \a sarray.
 */
__DZCO_EXPORT dzSysArray *dzSysArrayFromZTK(dzSysArray *sarray, ZTK *ztk);
/*! \brief print an array of systems to the current position of a ZTK file. */
__DZCO_EXPORT void dzSysArrayFPrintZTK(FILE *fp, const dzSysArray *sys);

/*! \brief read a ZTK file and create an array of systems.
 *
 * dzSysArrayReadZTK() reads a ZTK file \a filename, and creates an array of systems \a sarray in the same
 * way with dzSysArrayFromZTK(). It returns the null pointer if it fails, or \a sarray otherwise.
 */
__DZCO_EXPORT dzSysArray *dzSysArrayReadZTK(dzSysArray *sarray, const char filename[]);
/*! \brief write an array of systems to a file in ZTK format. */
__DZCO_EXPORT bool dzSysArrayWriteZTK(const dzSysArray *sarray, const char filename[]);

__END_DECLS

/* built-in system classes */

#include <dzco/dz_sys_misc.h> /* miscellenies */
#include <dzco/dz_sys_pid.h>  /* PID compensators */
#include <dzco/dz_sys_lag.h>  /* first-order and second-order lag systems */
#include <dzco/dz_sys_lin.h>  /* linear systems */
#include <dzco/dz_sys_tf.h>   /* transfer function by polynomial rational expression */
#include <dzco/dz_sys_nlin.h> /* nonlinear systems, which are not described in ZTK */
#include <dzco/dz_sys_kf.h>   /* Kalman filters; the extended and unscented ones are not described in ZTK */

#include <dzco/dz_sys_filt_maf.h> /* moving-average filter */
#include <dzco/dz_sys_filt_bw.h>  /* Butterworth filter */

#include <dzco/dz_sys_fg.h> /* function generators */

__BEGIN_DECLS

/* add a handle to the following list when you create a new system class. */
#define DZ_SYS_COM_ARRAY \
  dzSysCom *_dz_sys_com[] = {\
    &dz_sys_adder_com, &dz_sys_subtr_com, &dz_sys_limit_com,\
    &dz_sys_p_com, &dz_sys_i_com, &dz_sys_d_com, &dz_sys_pid_com, &dz_sys_qpd_com,\
    &dz_sys_fol_com, &dz_sys_sol_com, &dz_sys_pc_com, &dz_sys_adapt_com,\
    &dz_sys_lin_com,\
    &dz_sys_tf_com,\
    &dz_sys_kf_com,\
    &dz_sys_maf_com, &dz_sys_bw_com,\
    &dz_sys_step_com, &dz_sys_ramp_com, &dz_sys_sine_com, &dz_sys_whitenoise_com,\
    NULL,\
  }

__END_DECLS

#endif /* __DZ_SYS_H__ */
