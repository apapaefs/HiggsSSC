! GEM direct-photon reference at Born plus quark-box order before NLL matching.
program gem_continuum
  implicit none
  integer :: msel,msub(200),kfin(2,-40:40),mstp(200),msti(200),mrlu(6)
  real :: ckin(200),parp(200),pari(200),rrlu(100)
  common/pysubs/msel,msub,kfin,ckin
  common/pypars/mstp,parp,msti,pari
  common/ludatr/mrlu,rrlu
  integer :: seed,n,ev,ptmin
  character(32) :: arg
  call get_command_argument(1,arg)
  read(arg,*) ptmin
  call get_command_argument(2,arg)
  read(arg,*) seed
  call get_command_argument(3,arg)
  read(arg,*) n
  if (ptmin<=0.or.n<1.or.seed<1) error stop 'Invalid run parameters'
  mrlu(1)=seed
  mstp(51)=1
  msel=0
  msub(18)=1
  msub(114)=1
  ! Set the photon-pair hard mass range wider than the reconstructed bins.
  ckin(1)=60.
  ckin(2)=240.
  ckin(3)=real(ptmin)
  call pyinit('CMS','p','p',40000.)
  do ev=1,n
    call pyevnt()
    call measure(seed,ev,msti(1))
  end do
  write(*,'(A,3I10,ES18.9)') 'RATE ',ptmin,seed,n,dble(pari(1))*1.d12
end program
