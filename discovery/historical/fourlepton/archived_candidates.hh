// Resolve a source with exactly four isolated leptons from its archived
// hypothesis. The detector response for these objects is common to the two
// selections.
struct ArchivedCandidate {
  bool definitive = false;
  bool passes = false;
  int channel = 0;
  double mass = 0.;
  double probability = 0.;
};

std::map<Long64_t, ArchivedCandidate> archived_candidates(TTree &tree) {
  Long64_t source;
  UInt_t mask;
  int channel, flavour[4], charge[4];
  double mass, z1, z2, pt[4], eta[4], phi[4], prob;
  tree.SetBranchStatus("*", 0);
  auto bind = [&](const char *key, void *p) {
    if (!tree.GetBranch(key))
      throw std::runtime_error(std::string("missing archived candidate ") +
                               key);
    tree.SetBranchStatus(key, 1);
    tree.SetBranchAddress(key, p);
  };
  bind("source_index", &source);
  bind("cut_mask", &mask);
  bind("channel", &channel);
  bind("m4l", &mass);
  bind("mZ1", &z1);
  bind("mZ2", &z2);
  bind("lepton_pt", pt);
  bind("lepton_eta", eta);
  bind("lepton_phi", phi);
  bind("lepton_flavour", flavour);
  bind("lepton_charge", charge);
  bind("hypothesis_probability", &prob);
  std::map<Long64_t, ArchivedCandidate> result;
  auto *mask_branch=tree.GetBranch("cut_mask");
  for (Long64_t n = 0; n < tree.GetEntries(); ++n) {
    if (mask_branch->GetEntry(n) <= 0)
      throw std::runtime_error("failed to read archived cut mask");
    if (!(mask & kIsolation)) continue;
    if (tree.GetEntry(n) <= 0)
      throw std::runtime_error("failed to read archived candidate");
    auto inserted = result.emplace(source, ArchivedCandidate{});
    auto &r = inserted.first->second;
    r.probability += prob;
    // Outcomes with >4 isolated leptons are always recomputed in the caller.
    if (!inserted.second)
      continue;
    r.channel = channel;
    r.mass = mass;
    if (!(mask & kOssfPairing)) {
      r.definitive = true;
      continue;
    }
    if (std::min(z1, z2) >= 10 && std::max(z1, z2) >= 70 &&
        std::max(z1, z2) <= 100) {
      r.passes = true;
      r.definitive = true;
      continue;
    }
    if (channel == 3) {
      r.definitive = true;
      continue;
    } // unique mixed-flavour pairing
    // Flight directions and momenta of all four leptons are saved, but
    // individual dressed energies are absent. Positivity lets us bound any
    // alternate pair's mass using E_total - sum(|p_i|). Only ambiguous windows
    // need a raw shower.
    std::array<FourVector, 4> p;
    FourVector total;
    for (int i = 0; i < 4; ++i) {
      p[i] = with_pt_eta_phi_mass(pt[i], eta[i], phi[i], 0.);
      total = total + p[i];
    }
    const double available =
        std::max(0., std::hypot(mass, total.pabs()) -
                         total.e) +
        1.e-7;
    bool ambiguous = false;
    for (int j = 1; j < 4; ++j) {
      if (flavour[j] != flavour[0] || charge[j] == charge[0])
        continue;
      int k = j == 1 ? 2 : 1;
      int l = 6 - j - k;
      if (flavour[k] != flavour[l] || charge[k] == charge[l])
        continue;
      auto a = p[0] + p[j], b = p[k] + p[l];
      double amin = std::max(0., a.mass() - 1.e-6),
             bmin = std::max(0., b.mass() - 1.e-6);
      a.e += available;
      b.e += available;
      double amax = a.mass() + 1.e-6, bmax = b.mass() + 1.e-6;
      if (std::min(amin, bmin) >= 10 && std::max(amin, bmin) >= 70 &&
          std::max(amax, bmax) <= 100) {
        r.passes = true;
        break;
      }
      if (std::min(amax, bmax) >= 10 && std::max(amax, bmax) >= 70 &&
          std::max(amin, bmin) <= 100)
        ambiguous = true;
    }
    r.definitive = r.passes || !ambiguous;
  }
  return result;
}
