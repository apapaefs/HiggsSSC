// Reuse the project's point-deposit calorimeter, segmentation and energy resolution.
#define GEM_SELECTION_HELPERS_ONLY
#include "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"

extern "C" int luchge_(const int*);
extern "C" struct { int n,k[5][4000]; float p[5][4000],v[5][4000]; } lujets_;

namespace {
bool primary_photon(int index, int process) {
  while (index>=0 && lujets_.k[1][index]==22) {
    // PYTHIA stores the two outgoing photons in slots 7 and 8 of the
    // documentation history. Occasionally a collinear copy appears first.
    if ((process==18 || process==114) && (index==6 || index==7) && lujets_.k[0][index]==21) return true;
    const int mother=lujets_.k[2][index]-1;
    if (mother<0 || mother>=index) return false;
    index=mother;
  }
  return process!=18 && process!=114 && index>=0 && lujets_.k[1][index]==25;
}
}

extern "C" void measure_(const int* seed,const int* event,const int* process) {
  std::vector<RawParticle> stable;
  std::vector<double> charges;
  std::vector<TaggedEM> photons;
  for (int i=0; i<lujets_.n; ++i) {
    if (lujets_.k[0][i]<=0 || lujets_.k[0][i]>10) continue;
    FourVector p{lujets_.p[0][i],lujets_.p[1][i],lujets_.p[2][i],lujets_.p[3][i]};
    const int id=std::abs(lujets_.k[1][i]);
    if (id==22 && primary_photon(i,*process)) {
      photons.push_back({static_cast<int>(stable.size()),id,
                         smear_em(p,true,object_seed(*seed,*event,90U,i))});
    }
    stable.push_back({p,id,p.pt(),p.eta(),p.phi()});
    charges.push_back(luchge_(&lujets_.k[1][i])/3.);
  }
  if (photons.size()!=2) throw std::runtime_error("Cannot identify both primary photons");
  const auto& p=photons[0].reco;
  const auto& q=photons[1].reco;
  const auto pair=p+q;
  std::array<double,2> activity{};
  std::array<FourVector,2> pointing;
  for (size_t j=0;j<photons.size();++j) {
    const auto &g=photons[j].reco;
    const double theta=2*std::atan(std::exp(-g.eta()));
    const double d=std::abs(g.eta())<1.01 ? 40. : 50.;
    TRandom3 random(object_seed(*seed,*event,92U,j));
    const double measured=std::clamp(random.Gaus(theta,.001*(d/std::sqrt(g.e)+.5)),1.e-8,M_PI-1.e-8);
    pointing[j]=massless_with_energy_direction(g.e,-std::log(std::tan(.5*measured)),g.phi());
  }
  int stage=0;
  if (p.pt()>20 && q.pt()>20 && in_em_fiducial(p,2.5) && in_em_fiducial(q,2.5)) {
    stage=1;
    bool isolated_pair=true;
    for (size_t j=0;j<photons.size();++j) {
      const auto& ph=photons[j];
      const auto cells=compute(stable,charges,ph,.45,true);
      activity[j]=cells.cell_iso_e;
      isolated_pair=isolated_pair && cells.cell_iso_e<5.;
    }
    if (isolated_pair) {
      stage=2;
      const double angle=2*p.pt()*q.pt()*std::sinh(p.eta()-q.eta())/
                         (pair.mass()*std::hypot(pair.mass(),pair.pt()));
      if (std::abs(angle)<.7) stage=3;
    }
  }
  const double cos_cs=2*p.pt()*q.pt()*std::sinh(p.eta()-q.eta())/
                      (pair.mass()*std::hypot(pair.mass(),pair.pt()));
  std::cout<<"PAIR "<<*process<<" "<<stage<<" "<<std::setprecision(10)<<pair.mass()
           <<" "<<(pointing[0]+pointing[1]).mass()<<" "<<activity[0]<<" "<<activity[1]
           <<" "<<(std::abs(cos_cs)<.7)<<"\n";
}
