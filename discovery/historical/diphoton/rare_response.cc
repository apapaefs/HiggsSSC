// Export the detector observables needed for genuine gamma-gamma and e-gamma
// pairs in the rare continuum. The Python reducer evaluates exclusive IDs.
#define GEM_SELECTION_HELPERS_ONLY
#include "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"

int main(int argc, char** argv) {
  if (argc != 5) throw std::invalid_argument("rare_response sample shower.root rows.csv response-seed");
  const std::string sample = argv[1];
  const bool single = (sample == "w_gamma" || sample == "z_gamma");
  if (!single && sample!="w_gammagamma" && sample!="z_gammagamma" && sample!="tt_gammagamma")
    throw std::invalid_argument("Unknown photon sample");
  const auto seed = std::stoul(argv[4]);
  TFile input(argv[2],"READ");
  auto* tree = dynamic_cast<TTree*>(input.Get("Data"));
  if (!tree) throw std::runtime_error("Missing shower Data tree");
  tree->SetBranchStatus("*",0);
  Ancestry graph;
  int n=0;
  static double p4[8][10000];
  double weight=0.;
  read(tree,"numparticles",&n);
  read(tree,"objects",p4);
  read(tree,"evweight",&weight);
  read(tree,"truthObject",&graph.object);
  read(tree,"truthPdg",&graph.pdg);
  read(tree,"truthParents",&graph.parents);
  read(tree,"truthParentOffsets",&graph.offsets);
  read(tree,"truthPrevious",&graph.previous);
  read(tree,"truthHard",&graph.hard);
  std::ofstream out(argv[3]);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out << std::setprecision(12) << "source,mass,abscos,iso_g,iso_other,cluster_g,cluster_other,other_pt\n";
  long long matched=0;
  for (Long64_t event=0;event<tree->GetEntries();++event) {
    if (tree->GetEntry(event)<=0 || n<0 || n>10000 || n!=int(graph.object->size()) || std::abs(weight-1.)>1.e-8)
      throw std::runtime_error("Invalid rare process shower");
    std::vector<RawParticle> stable;
    std::vector<double> charges;
    std::vector<TaggedEM> photons, electrons;
    int hardphotons=0;
    for (int i=0;i<n;++i) {
      FourVector p{p4[1][i],p4[2][i],p4[3][i],p4[0][i]};
      int id=std::abs(int(p4[4][i]));
      stable.push_back({p,id,p.pt(),p.eta(),p.phi()});
      charges.push_back(p4[5][i]);
      if (id!=22 && !(single && id==11)) continue;
      int origin=graph.hard_copy(i);
      if (id==22 && origin<0) continue;
      if (id==22) ++hardphotons;
      if (id==11 && origin<0) {
        const auto parents=graph.first_parents(graph.object->at(i));
        if (!graph.parent_is(parents,23) && !graph.parent_is(parents,24)) continue;
      }
      const auto reco=smear_em(p,true,object_seed(seed,event,id==22 ? 90U:91U,i));
      if (!in_em_fiducial(reco,2.5)) continue;
      (id==22 ? photons:electrons).push_back({i,id,reco});
    }
    if (hardphotons==(single?1:2)) ++matched;
    if (photons.size()!=(single?1u:2u)) continue;
    std::vector<TaggedEM> others=single ? electrons:std::vector<TaggedEM>{photons[1]};
    if (others.empty()) continue;
    std::sort(others.begin(),others.end(),[](const auto& x,const auto& y){return x.reco.pt()>y.reco.pt();});
    auto features=[&](const TaggedEM& o) {
      auto f=compute(stable,charges,o,.45,true);
      const auto& s=stable[o.index];
      const double et=s.p.e/std::cosh(locate(s.eta,s.phi,true).eta);
      const bool cluster=(.95*et+f.core3_em_et>.90*(et+f.core_em_et))
                      && f.core_had_et<.10*(et+f.core_em_et) && f.extra_track_pt<=1.;
      return std::make_pair(f.cell_iso_et,cluster);
    };
    const auto& g=photons[0];
    const auto gf=features(g);
    for (const auto& o:others) {
      const auto of=features(o);
      const auto pair=g.reco+o.reco;
      double m=pair.mass();
      if (m<=0.) continue;
      double cs=std::abs(2*g.reco.pt()*o.reco.pt()*std::sinh(g.reco.eta()-o.reco.eta())/
                         (m*std::hypot(m,pair.pt())));
      out<<event<<','<<m<<','<<cs<<','<<gf.first<<','<<of.first<<','<<gf.second<<','<<of.second<<','<<o.reco.pt()<<'\n';
    }
  }
  std::cerr<<"matched_ME_photon_multiplicity "<<matched<<"/"<<tree->GetEntries()<<"\n";
}
