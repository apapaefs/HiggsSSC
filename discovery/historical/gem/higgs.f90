! Historical signal mixture from GEM TN-93-373, sections 3.1 and 4.2.
program gem_diphoton
  implicit none
  integer :: msel,msub(200),kfin(2,-40:40),mstp(200),msti(200)
  integer :: mdcy(500,3),mdme(2000,2),kfdp(2000,5),mrlu(6),kchg(500,3)
  real :: ckin(200),parp(200),pari(200),brat(2000),rrlu(100)
  real :: pmas(500,4),parf(2000),vckm(4,4)
  common/pysubs/msel,msub,kfin,ckin
  common/pypars/mstp,parp,msti,pari
  common/ludat2/kchg,pmas,parf,vckm
  common/ludat3/mdcy,mdme,brat,kfdp
  common/ludatr/mrlu,rrlu
  integer :: seed,n,mass,i,ev,channels
  character(32) :: arg
  call get_command_argument(1,arg)
  read(arg,*) mass
  call get_command_argument(2,arg)
  read(arg,*) seed
  call get_command_argument(3,arg)
  read(arg,*) n
  if (mass<80.or.mass>160.or.n<1.or.seed<1) error stop 'Invalid run parameters'
  mrlu(1)=seed
  pmas(25,1)=real(mass)
  pmas(6,1)=140.
  pmas(5,1)=5.
  mstp(51)=1
  msel=0
  msub(3)=1
  msub(102)=1
  msub(123)=1
  msub(124)=1
  channels=0
  do i=mdcy(25,2),mdcy(25,2)+mdcy(25,3)-1
    mdme(i,1)=0
    if (kfdp(i,1)==22.and.kfdp(i,2)==22) then
      mdme(i,1)=1
      channels=channels+1
    end if
  end do
  if (channels/=1) error stop 'Wrong number of diphoton decay modes'
  call pyinit('CMS','p','p',40000.)
  do ev=1,n
    call pyevnt()
    call measure(seed,ev,msti(1))
  end do
  ! PYTHIA reports the enabled final-state cross section in mb.
  write(*,'(A,3I10,ES18.9)') 'RATE ',mass,seed,n,dble(pari(1))*1.d12
end program
