      double precision function gemfid(a,b,m)
      implicit none
      double precision a(4),b(4),m,eta1,eta2,pt1,pt2,qt,costh
      character(len=16) geometry
      integer atlas
      save atlas
      data atlas/-1/
      if (atlas.eq.-1) then
        call get_environment_variable('DIPHOX_DETECTOR',geometry)
        atlas=0
        if (trim(geometry).eq.'ATLAS') atlas=1
      endif
      gemfid=0d0
      pt1=dsqrt(a(2)**2+a(3)**2)
      pt2=dsqrt(b(2)**2+b(3)**2)
      if (m.le.0d0.or.min(pt1,pt2).le.20d0) return
      eta1=dabs(dasinh(a(4)/pt1))
      eta2=dabs(dasinh(b(4)/pt2))
      if (atlas.eq.1) then
        if (min(pt1,pt2).le.25d0.or.max(pt1,pt2).le.40d0) return
        if (max(eta1,eta2).ge.2.37d0) return
        if (eta1.gt.1.37d0.and.eta1.lt.1.52d0) return
        if (eta2.gt.1.37d0.and.eta2.lt.1.52d0) return
        gemfid=1d0
        return
      endif
      if (min(eta1,eta2).le.0.1d0.or.max(eta1,eta2).ge.2.5d0)
     &    return
      if (eta1.gt.1.01d0.and.eta1.lt.1.16d0) return
      if (eta2.gt.1.01d0.and.eta2.lt.1.16d0) return
      qt=dsqrt((a(2)+b(2))**2+(a(3)+b(3))**2)
      costh=2d0*(a(4)*b(1)-b(4)*a(1))/(m*dsqrt(m*m+qt*qt))
      if (dabs(costh).lt.0.7d0) gemfid=1d0
      end
