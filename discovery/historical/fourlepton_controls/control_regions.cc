// Isolation sidebands and instrumental-fake opportunities on the same SSC showers.
#define SSC_GEM_CUTFLOW_LIBRARY
#include "gem_cutflow.cc"

namespace {
struct Candidate {
  Lepton lepton;
  int object;
  int origin; // 0 = real lepton, 1 = jet, 2 = photon
};

void inspect(TTree &tree, uint64_t seed, std::ostream &out) {
  static double raw[8][kMaxParticles], jets[5][kMaxRecoObjects], bjets[5][kMaxRecoObjects];
  int n=0, nj=0, nb=0;
  double weight=0;
  tree.SetBranchStatus("*",0);
  auto bind = [&](const char *key, void *buffer) {
    if(!tree.GetBranch(key)) throw std::runtime_error(std::string("missing branch ")+key);
    tree.SetBranchStatus(key,1);
    tree.SetBranchAddress(key,buffer);
  };
  bind("numparticles",&n); bind("objects",raw); bind("evweight",&weight);
  bind("numJets",&nj); bind("theJets",jets); bind("numbJets",&nb); bind("thebJets",bjets);
  if (tree.GetMaximum("numparticles")>kMaxParticles || tree.GetMaximum("numJets")>kMaxRecoObjects ||
      tree.GetMaximum("numbJets")>kMaxRecoObjects) throw std::runtime_error("array dimensions exceeded");
  Config cfg; cfg.response_profile=ResponseProfile::Ssc; cfg.seed=seed;
  Diagnostics diag;
  out << "source,type,visible_fraction,channel,mass_gev,weighted_hypotheses\n" << std::setprecision(12);
  for(Long64_t source=0;source<tree.GetEntries();++source) {
    if(tree.GetEntry(source)<=0 || !std::isfinite(weight)) throw std::runtime_error("invalid event");
    std::vector<Particle> final;
    for(int i=0;i<n;++i) final.push_back({from_array(raw,i),int(std::lround(raw[4][i])),i});
    auto leptons=response_leptons(final,cfg,source,diag);
    std::vector<int> loose;
    for(size_t i=0;i<leptons.size();++i) {
      auto &l=leptons[i];
      if(passes_kinematic_acceptance(l,cfg) && passes_electron_crack_acceptance(l,cfg) &&
         l.isolation_et<10.) loose.push_back(int(i));
    }
    // Independent of any unknown jet fake probability, using one best loose quadruplet.
    auto selected=gem_pair(leptons,loose);
    if(selected.has_pairing) {
      int fail=0; double prob=1.;
      for(int i:selected.lepton_indices) {
        fail+=!passes_isolation(leptons[i],cfg);
        prob*=leptons[i].efficiency;
      }
      if(fail==1 || fail==2) {
        int chan=classify_channel(selected.lepton_indices,leptons);
        out<<source<<','<<(fail==1?"3P1F":"2P2F")<<",1,"<<chan<<','<<selected.four_lepton.mass()
           <<','<<weight*prob*trigger_efficiency(chan,cfg)<<'\n';
      }
    }
    std::vector<Candidate> prompt;
    for(int i:loose) if(passes_baseline(leptons[i],cfg)) prompt.push_back({leptons[i],i,0});
    if(prompt.size()<2) continue;
    for(double fraction:{0.5,1.0}) {
      auto candidates=prompt;
      int object=int(leptons.size());
      auto add = [&](const FourVector &mom, int origin) {
        ++object;
        if(mom.pt()*fraction<=10 || std::abs(mom.eta())>=2.5) return;
        for(const auto &real:prompt) if(delta_r(mom,real.lepton.reconstructed)<.35) return;
        for(int pdg:{11,-11,13,-13}) {
          if(origin==2 && std::abs(pdg)!=11) continue;
          Lepton lep;
          lep.pdg_id=pdg; lep.flavour=std::abs(pdg); lep.charge=pdg>0?-1:1;
          lep.reconstructed=with_pt_eta_phi_mass(fraction*mom.pt(),mom.eta(),mom.phi(),0.);
          lep.source_index=n+object;
          if(passes_electron_crack_acceptance(lep,cfg)) candidates.push_back({lep,object,origin});
        }
      };
      for(int i=0;i<nj;++i) add(from_reco_array(jets,i),1);
      for(int i=0;i<nb;++i) add(from_reco_array(bjets,i),1);
      for(const auto &p:final) if(p.pdg_id==22) add(p.p4,2);
      std::vector<Lepton> all;
      for(const auto &c:candidates) all.push_back(c.lepton);
      // Count all compatible quadruplets. A union bound can use these coefficients with
      // specified upper single/joint probabilities for each charge/flavour assignment.
      for(size_t a=0;a<prompt.size();++a) for(size_t b=a+1;b<prompt.size();++b)
      for(size_t c=b+1;c<candidates.size();++c)
      for(size_t d=std::max(c+1,prompt.size());d<candidates.size();++d) {
        auto &third=candidates[c], &fourth=candidates[d];
        if(third.object==fourth.object || delta_r(third.lepton.reconstructed,fourth.lepton.reconstructed)<.35) continue;
        std::vector<int> indices={int(a),int(b),int(c),int(d)};
        auto p=gem_pair(all,indices);
        if(!p.has_pairing) continue;
        double mass=p.four_lepton.mass();
        if(mass<100 || mass>=170) continue;
        auto probe = [](const Candidate &candidate) -> std::string {
          if(candidate.origin==2) return "ge";
          return candidate.lepton.flavour==11 ? "je" : "jmu";
        };
        std::string label=probe(fourth);
        if(third.origin) {
          auto other=probe(third);
          label=std::min(label,other)+"+"+std::max(label,other);
        }
        out<<source<<','<<label<<','<<fraction<<','<<classify_channel(p.lepton_indices,all)
           <<','<<mass<<','<<weight<<'\n';
      }
    }
  }
}
}

int main(int argc,char **argv) {
  if(argc!=4) { std::cerr<<"usage: control_regions shower.root seed output.csv\n"; return 2; }
  try {
    TFile file(argv[1],"READ");
    auto *tree=dynamic_cast<TTree*>(file.Get("Data"));
    if(!tree) throw std::runtime_error("missing Data");
    std::ofstream out(argv[3]); if(!out) throw std::runtime_error("cannot create output");
    inspect(*tree,std::stoull(argv[2]),out);
    if(!out.good()) throw std::runtime_error("incomplete output");
  } catch(const std::exception &err) { std::cerr<<err.what()<<"\n"; return 1; }
}
