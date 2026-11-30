// Unisolated four-lepton candidates for the SDC parametrized heavy-flavour
// check.
#define main project_fourlepton_analyzer_main
#include "HwSimPostAnalysis_fourlepton.cc"
#undef main

int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  TFile input(argv[1], "READ");
  auto *tree = dynamic_cast<TTree *>(input.Get("Data"));
  if (!tree)
    return 3;
  static double objects[8][kMaxParticles];
  double weight = 0;
  int count = 0;
  tree->SetBranchStatus("*", 0);
  for (auto key : {"numparticles", "objects", "evweight"}) {
    if (!tree->GetBranch(key))
      return 4;
    tree->SetBranchStatus(key, 1);
  }
  if (tree->GetMaximum("numparticles") > kMaxParticles)
    return 5;
  tree->SetBranchAddress("numparticles", &count);
  tree->SetBranchAddress("objects", objects);
  tree->SetBranchAddress("evweight", &weight);
  std::cout << std::setprecision(17) << "source,mass_gev,weight\n";
  for (Long64_t e = 0; e < tree->GetEntries(); ++e) {
    if (tree->GetEntry(e) <= 0 || count < 0 || count > kMaxParticles ||
        !std::isfinite(weight))
      return 6;
    std::vector<Particle> particles;
    for (int i = 0; i < count; ++i) {
      int pid = int(std::lround(objects[4][i]));
      if (abs(pid) == 11 || abs(pid) == 13 || pid == 22)
        particles.push_back({from_array(objects, i), pid, i});
    }
    auto leptons = build_dressed_leptons(particles);
    leptons.erase(std::remove_if(leptons.begin(), leptons.end(),
                                 [](const Lepton &l) {
                                   return l.dressed.pt() <= 10 ||
                                          std::abs(l.dressed.eta()) >= 2.5;
                                 }),
                  leptons.end());
    if (leptons.size() < 4)
      continue;
    std::stable_sort(leptons.begin(), leptons.end(),
                     [](const Lepton &a, const Lepton &b) {
                       return a.dressed.pt() > b.dressed.pt();
                     });
    if (leptons[1].dressed.pt() <= 20)
      continue;
    int a = -1, b = -1;
    double nearest = 1.e9;
    for (int i = 0; i < 4; ++i)
      for (int j = i + 1; j < 4; ++j)
        if (is_ossf(leptons[i], leptons[j])) {
          double d = std::abs((leptons[i].dressed + leptons[j].dressed).mass() -
                              kZMassGeV);
          if (d < nearest) {
            a = i;
            b = j;
            nearest = d;
          }
        }
    if (nearest > 10)
      continue;
    std::vector<int> other;
    for (int i = 0; i < 4; ++i)
      if (i != a && i != b)
        other.push_back(i);
    if (!is_ossf(leptons[other[0]], leptons[other[1]]) ||
        (leptons[other[0]].dressed + leptons[other[1]].dressed).mass() <= 20)
      continue;
    FourVector sum;
    for (int i = 0; i < 4; ++i)
      sum = sum + leptons[i].dressed;
    std::cout << e << ',' << sum.mass() << ',' << weight << '\n';
  }
}
