# $Header:$
#
# makefile (GNU make) for
#
# pseudopotential generating program      make fhipp.x
# pseudopotential testing program         make pslp.x
# removing garbage                        make clean
#
# ---- begin settings ----

# FC      = g77
# FFLAGS  =
FC      = gfortran
FFLAGS  = -O2 -std=legacy -fd-lines-as-comments

CC      = gcc
CFLAGS  = -O2

# Path to LibXC installation (set LIBXC_DIR= to build without LibXC)
LIBXC_DIR  = /home/cody/install/libxc/libxc-7.0.0/build
# Extra math/runtime libraries needed if libxc.a was built with Intel compilers (icx/icc);
# leave empty if libxc was built with GCC.
ONEAPI_LIB = /home/cody/intel/oneapi/compiler/latest/lib

LD      = $(FC)
LDFLAGS = $(FFLAGS)

# LIB = essl        use ESSL library
# LIB = lapack      use LAPACK public domain routines
# LIB = linux-g77   use LAPACK with g77 under linux, here ../lib/libFREE.a 
#                   is included without options AFTER the object files
# LIB = essl
# LIB = lapack
  LIB = linux-g77

# ---- end settings ----

ifeq ($(LIB),essl)
        MODE    = ESSL
        LIBS    = -lessl
endif
ifeq ($(LIB),lapack)
        MODE    = LAPACK
        LIBS    = -L../lib -lFREE
endif
ifeq ($(LIB),linux-g77)
        MODE    = LAPACK
        LIBS    = ../lib/libFREE.a
endif

ifneq ($(strip $(LIBXC_DIR)),)
        CFLAGS     += -I$(LIBXC_DIR)/include
        LDFLAGS    += -no-pie
        OBJ_LIBXC   = xclibxc.o libxc_wrap.o
        LIBXC_LIBS  = $(LIBXC_DIR)/lib/libxc.a
        ifneq ($(strip $(ONEAPI_LIB)),)
                LIBXC_LIBS += $(ONEAPI_LIB)/libsvml.a $(ONEAPI_LIB)/libimf.a $(ONEAPI_LIB)/libirc.a
        endif
        LIBXC_LIBS += -lm
else
        OBJ_LIBXC   = xclibxc.o libxc_stub.o
        LIBXC_LIBS  =
endif

OBJ_FHIPP         = fhipp.o ncpp.o hamann.o tromar$(MODE).o dnlcc7$(MODE).o defrtm.o mcscf.o mcscf_bridge.o

OBJ_PSLP          = pslp.o rcovalent.o ppcheck.o derlkb.o

OBJ_MCSCF         = mcscf_main.o mcscf_bridge.o mcscf.o labelmap.o $(OBJ_LIBXC)

OBJ_SPECTRAL_TEST = klbyii$(MODE).o laguerre.o gaussq.o 

OBJ_KINETIC_TEST  = kinkon.o dfbt_srt.o bessel.o

OBJ_SHARED        = outwfct.o labelmap.o ggarad.o gga91_sr.o \
                    bpgcxc.o ldaxc.o corlyp.o pbe.o relxc.o \
                    logmesh.o atomini.o sratom_n.o psatom.o vestat.o vexcor.o dftseq.o \
                    atoaux.o darraux.o anderson.o moment.o sic.o $(OBJ_LIBXC)

OBJ_ESSL          = dgef.o dges.o dspev.o errsav.o errset.o einfo.o

all : fhipp.x pslp.x mcscf.x

OBJ_FHIPP_X = $(OBJ_FHIPP) $(OBJ_SHARED)

OBJ_PSLP_X  = $(OBJ_PSLP) $(OBJ_SHARED) $(OBJ_SPECTRAL_TEST) $(OBJ_KINETIC_TEST)

%.o : %.f
	$(FC) $(FFLAGS) -c $*.f

%.o : %.c
	$(CC) $(CFLAGS) -c $*.c

fhipp.x : $(OBJ_FHIPP_X) $(LIBS)
	$(LD) $(LDFLAGS) -o $@ $(OBJ_FHIPP_X) $(LIBS) $(LIBXC_LIBS)

pslp.x : $(OBJ_PSLP_X) $(LIBS)
	$(LD) $(LDFLAGS) -o $@ $(OBJ_PSLP_X) $(LIBS) $(LIBXC_LIBS)

mcscf.x : $(OBJ_MCSCF) $(LIBS)
	$(LD) $(LDFLAGS) -o $@ $(OBJ_MCSCF) $(LIBS) $(LIBXC_LIBS)

$(OBJ_SPECTRAL_TEST) : basis.h gauss.h

fhipp.o ncpp.o pslp.o dftseq.o logmesh.o : default.h

$(OBJ_PSLP) $(OBJ_FHIPP) : parameter.h

$(LIBS) :
ifeq ($(MODE),LAPACK)
	cd ../lib; $(MAKE) -f make.libFREE
endif

clean :
	rm -f *.o 

# contents
#
#   fhipp.f           main
#   ncpp.f            pseudopotentials
#   hamann.f          hamann generator
#   tromar.f          troullier-martins generator
#   dnlcc7.f          pseudocore generator
#   defrtm.f          default cutoff radii for troullier-martins 

#   pslp.f            main
#   psatom.f          pseudoatom
#   rcovalent.f       radii for logarithmic derivatives
#   ppcheck.f         log derivatives & ghost state analysis
#   derlkb.f          radial integrator for separable case

#   labelmap.f        labels for elements and XC functionals
#   outwfct.f         output subroutines
#   ggarad.f          gradient-corrected xc
#   gga91_sr.f        Perdew/Wang GGA91 xc
#   bpgcxc.f          Becke/Perdew xc
#   ldaxc.f           various LDA xc 
#   corlyp.f          Lee/Yang/Parr c
#   pbe.f             Burke/Perdew/Ernzerhof GGA
#   relxc.f           MacDonald/Vosko relativsitic correction of LDA
#   atomini.f         potential initialisation
#   logmesh.f         radial mesh initialisation
#   sratom_n.f        all-electron atom
#   vestat.f          Poisson & Hartree
#   vexcor.f          exchange-correlation 
#   dftseq.f          radial deq solver
#   atoaux.f          predictor-corrector auxiliaries
#   darraux.f         array manipulation auxiliary
#   anderson.f        potential mixer
#   moment.f          radial moments etc.

#   parameter.h       array dimensions
#   default.h         mesh & accuracy settings

#   klbyii.f          nonlocal hamiltonian in polynomial representation
#   laguerre.f        auxiliary: associated laguerre polynomials
#   gauss.f           gauss quadrature 
#   gauss.h           gauss quadrature weights and absissas
#   basis.h           scaling parameters for laguerre polynomials

#   kinkon.f          fourier analysis of wavefunctions
#   dfbt_srt.f        fourier bessel transform
#   bessel.f          bessel functions
