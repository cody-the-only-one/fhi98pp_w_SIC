c $Header:$
c parameter file for pseudopotential routines 
c mx .......... radial mesh index
c ms .......... states index
      integer   mx,ms
      parameter (mx=4000)
      parameter (ms=20)
c ie .......... error output unit
c iofhipp ..... regular fhipp output unit 
c iopslp ...... regular pslp output unit 
      integer   ie,iofhipp,iopslp
      parameter (ie=6)
      parameter (iofhipp=23)
      parameter (iopslp=6)
