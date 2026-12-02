      subroutine ct_log(label,val,ilead)
c     ilead is the first particle index to tell e.g. SC_ijk from SC_kij
      implicit none
      character*(*) label
      double precision val
      integer ilead
      logical consistency_check
      common/cconscheck/consistency_check
      if(consistency_check) write(88,*) label, ilead, val
      end
