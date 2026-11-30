C     Complete tree-level p p -> 4l j j (Higgs diagrams excluded).
C     MG external legs 3:6 are the ordered leptons; the thin Python
C     wrapper validates this for every partonic subprocess in leshouche.inc.
      integer i,j
      double precision pl(0:3),m4sq,mlow,mhigh,msum
      double precision pair1,pair2,pt2
      double precision lo,hi
      parameter (lo=116d0,hi=134d0)
      dummy_cuts=.false.
      do i=3,6
         pt2=p(1,i)**2+p(2,i)**2
         if (pt2.lt.36d0) return
      enddo
      do j=0,3
         pl(j)=p(j,3)+p(j,4)+p(j,5)+p(j,6)
      enddo
      m4sq=pl(0)**2-pl(1)**2-pl(2)**2-pl(3)**2
      if (m4sq.lt.lo**2.or.m4sq.gt.hi**2) return
      do i=1,NUM_PAIRINGS
         if(i.eq.1) then
            pair1=msum(p(0,3),p(0,4))
            pair2=msum(p(0,5),p(0,6))
         else
            pair1=msum(p(0,3),p(0,6))
            pair2=msum(p(0,4),p(0,5))
         endif
         mlow=min(pair1,pair2)
         mhigh=max(pair1,pair2)
         if(mlow.gt.6d0**2.and.mhigh.gt.60d0**2
     &                       .and.mhigh.lt.110d0**2) then
            dummy_cuts=.true.
            return
         endif
      enddo
      return
      end

      double precision function msum(pa,pb)
      implicit none
      double precision pa(0:3),pb(0:3)
      msum=(pa(0)+pb(0))**2-(pa(1)+pb(1))**2
     &    -(pa(2)+pb(2))**2-(pa(3)+pb(3))**2
