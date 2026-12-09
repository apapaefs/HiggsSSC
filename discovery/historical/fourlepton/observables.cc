// Reconstruct m(Z2) and the softest-lepton pT on each selected four-lepton source.
#define SSC_GEM_CUTFLOW_LIBRARY
#include "gem_cutflow.cc"
#include <fstream>
#include <set>
#include <sstream>
#include <tuple>

int main(int argc, char **argv) {
  if (argc != 5) {
    std::cerr << "Usage: observables shower.root seed selected.csv result.csv\n";
    return 2;
  }
  std::set<Long64_t> requested;
  std::ifstream selected(argv[3]);
  if (!selected) throw std::runtime_error("Missing candidate file");
  std::string line;
  std::getline(selected,line);
  while (std::getline(selected,line)) {
    std::istringstream row(line);
    std::string source,channel,mass;
    std::getline(row,source,','); std::getline(row,channel,','); std::getline(row,mass,',');
    if (std::stod(mass) >= 110. && std::stod(mass) < 160.) requested.insert(std::stoll(source));
  }
  std::ofstream out(argv[4]);
  out.exceptions(std::ios::failbit|std::ios::badbit);
  out<<std::setprecision(17)<<"source,channel,mass_gev,generator_weight,response_probability,z2_gev,softest_pt_gev\n";
  if (requested.empty()) return 0;
  TFile input(argv[1],"READ");
  auto *tree=dynamic_cast<TTree *>(input.Get("Data"));
  if (!tree) throw std::runtime_error("Missing Data tree");
  static double objects[8][kMaxParticles];
  int n=0;
  double weight=0;
  tree->SetBranchStatus("*",0);
  for (auto key : {"numparticles","objects","evweight"}) {
    if (!tree->GetBranch(key)) throw std::runtime_error("Input branch missing");
    tree->SetBranchStatus(key,1);
  }
  tree->SetBranchAddress("numparticles",&n);
  tree->SetBranchAddress("objects",objects);
  tree->SetBranchAddress("evweight",&weight);
  Config config;
  config.response_profile=ResponseProfile::Ssc;
  config.seed=std::stoull(argv[2]);
  Diagnostics diagnostics;
  for (auto src : requested) {
    // A TChain selects a component using the global entry. Its branches use the local entry.
    const auto local=tree->LoadTree(src);
    if (local<0 || tree->GetBranch("numparticles")->GetEntry(local)<=0 || n<0 || n>kMaxParticles ||
        tree->GetEntry(src)<=0) throw std::runtime_error("Invalid input entry");
    std::vector<Particle> particles;
    for (int i=0;i<n;++i) particles.push_back({from_array(objects,i),int(std::lround(objects[4][i])),i});
    auto leptons=response_leptons(particles,config,src,diagnostics);
    std::vector<int> good;
    for (size_t i=0;i<leptons.size();++i)
      if (passes_kinematic_acceptance(leptons[i],config) && passes_electron_crack_acceptance(leptons[i],config) && passes_isolation(leptons[i],config))
        good.push_back(i);
    if (good.size()>16) throw std::runtime_error("Too many isolated leptons");
    std::map<std::tuple<int,double,double,double>,double> outcomes;
    for (unsigned mask=0;mask<(1u<<good.size());++mask) {
      if (__builtin_popcount(mask)<4) continue;
      double pr=1.;
      std::vector<int> detected;
      for (size_t j=0;j<good.size();++j) {
        double eff=leptons[good[j]].efficiency;
        bool found=(mask&(1u<<j))!=0;
        pr*=found?eff:1-eff;
        if (found) detected.push_back(good[j]);
      }
      auto pair=gem_pair(leptons,detected);
      double m=pair.four_lepton.mass();
      if (!pair.has_pairing || m<110 || m>=160) continue;
      int f=classify_channel(pair.lepton_indices,leptons);
      double pt=1e10;
      for (int index : pair.lepton_indices) pt=std::min(pt,leptons[index].reconstructed.pt());
      outcomes[{f,m,pair.z2.mass(),pt}]+=pr*trigger_efficiency(f,config);
    }
    for (const auto &[key,prob] : outcomes) {
      const auto &[flavour,m,z2,pt]=key;
      out<<src<<','<<flavour<<','<<m<<','<<weight<<','<<prob<<','<<z2<<','<<pt<<'\n';
    }
  }
}
