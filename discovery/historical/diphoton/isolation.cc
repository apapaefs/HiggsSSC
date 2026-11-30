// Paired cone-isolation and jet-veto response using the same hard photons and jets.
#define GEM_SELECTION_HELPERS_ONLY
#include "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"

int main(int argc,char** argv) {
  if(argc!=5) throw std::invalid_argument("isolation mode root csv seed");
  std::string mode=argv[1];
  bool gj=(mode=="bkg_gamma_j");
  if(!gj && mode!="bkg_prompt_aa") throw std::invalid_argument("Unknown continuum sample");
  unsigned seed=std::stoul(argv[4]);
  Config cfg;
  TFile file(argv[2],"READ");
  auto* tree=dynamic_cast<TTree*>(file.Get("Data"));
  if(!tree) throw std::runtime_error("Missing Data tree");
  tree->SetBranchStatus("*",0);
  int n=0, nj=0, nb=0, np=0;
  static double particles[8][10000], jets[5][100], bjets[5][100], partons[5][100];
  double weight=0.;
  Ancestry graph;
  read(tree,"objects",particles);read(tree,"numparticles",&n);read(tree,"evweight",&weight);
  read(tree,"theJets",jets);read(tree,"numJets",&nj);read(tree,"thebJets",bjets);read(tree,"numbJets",&nb);
  read(tree,"partons",partons);read(tree,"numoutgoing",&np);
  read(tree,"truthObject",&graph.object);read(tree,"truthPdg",&graph.pdg);read(tree,"truthHard",&graph.hard);
  read(tree,"truthParents",&graph.parents);read(tree,"truthParentOffsets",&graph.offsets);read(tree,"truthPrevious",&graph.previous);
  std::ofstream out(argv[3]);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out<<std::setprecision(12)<<"mass,weight,abscos,old,iso1,iso2,cluster\n";
  for(Long64_t e=0;e<tree->GetEntries();++e) {
    if(tree->GetEntry(e)<=0 || n<0 || n>10000 || n!=int(graph.object->size())) throw std::runtime_error("Malformed event");
    std::vector<RawParticle> stable;
    std::vector<double> charges;
    std::vector<TaggedEM> em;
    for(int i=0;i<n;++i) {
      const FourVector p{particles[1][i],particles[2][i],particles[3][i],particles[0][i]};
      const int id=std::abs(int(particles[4][i]));
      stable.push_back({p,id,p.pt(),p.eta(),p.phi()});charges.push_back(particles[5][i]);
      if(id!=22 || p.pt()<10. || graph.hard_copy(i)<0) continue;
      const auto reco=smear_em(p,true,object_seed(seed,e,90U,i));
      if(in_em_fiducial(reco,2.5)) em.push_back({i,id,reco});
    }
    if(em.size()!=(gj?1u:2u)) continue;
    std::vector<Candidate> veto,fakes;
    for(int c=0;c<2;++c) {
      const auto* data=c?bjets:jets;
      for(int j=0;j<std::min(100,c?nb:nj);++j) {
        Candidate jet;
        jet.original=array_four_vector(data,j);
        if(!(jet.original.e>0.)) continue;
        jet.is_b_jet=c;jet.input_index=j;
        jet.reconstructed=smear_jet(jet.original,object_seed(seed,e,20U+c,j));
        if(in_isolation_jet_fiducial(jet.reconstructed)) veto.push_back(jet);
        jet.reconstructed=smear_em(jet.original,true,object_seed(seed,e,30U+c,j));
        if(gj && in_em_fiducial(jet.reconstructed,2.5) && delta_r(jet.reconstructed,em[0].reco)>.45)
          fakes.push_back(jet);
      }
    }
    FourVector other;
    int flavour=0;
    if(gj) {
      if(fakes.empty()) continue;
      sort_by_pt(fakes);
      auto chosen=choose_fake_jet(fakes,std::min(np,100),partons,true);
      other=chosen.candidate.reconstructed;
      flavour=chosen.matched_parton_id;
    } else other=em[1].reco;
    auto first=em[0].reco;
    auto pair=first+other;
    double m=pair.mass();
    if(m<70 || m>=170) continue;
    const double cs=std::abs(2*first.pt()*other.pt()*std::sinh(first.eta()-other.eta())/(m*std::hypot(m,pair.pt())));
    if(cs>=.7) continue;
    double efficiency=photon_efficiency_for_mass(m,cfg);
    double factor=.988*efficiency*(gj ? jet_to_photon_fake_rate(m,flavour,cfg.unmatched_jet_quark_fraction,1.):efficiency);
    bool cluster=true, jet_veto=true;
    double activity[2]={0.,0.};
    for(size_t i=0;i<em.size();++i) {
      const auto& g=em[i];
      auto f=compute(stable,charges,g,.45,true);
      const auto& s=stable[g.index];
      double et=s.p.e/std::cosh(locate(s.eta,s.phi,true).eta);
      activity[i]=f.cell_iso_et;
      cluster=cluster && .95*et+f.core3_em_et>.90*(et+f.core_em_et)
                      && f.core_had_et<.10*(et+f.core_em_et) && f.extra_track_pt<=1.;
      jet_veto=jet_veto && photon_isolated_from_jets(g.reco,veto);
    }
    out<<m<<','<<weight*factor<<','<<cs<<','<<jet_veto<<','<<activity[0]<<','<<activity[1]<<','<<cluster<<'\n';
  }
}
