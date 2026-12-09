// Replay the GEM §6.2 cuts directly on the project's saved showers.
#define main project_fourlepton_analyzer_main
#include "HwSimPostAnalysis_fourlepton.cc"
#undef main
#include <map>
#include <memory>

namespace {
#include "archived_candidates.hh"
PairingChoice gem_pair(const std::vector<Lepton> &leptons,
                       const std::vector<int> &found) {
  PairingChoice best;
  for (size_t i = 0; i < found.size(); ++i)
    for (size_t j = i + 1; j < found.size(); ++j) {
      const int a = found[i], b = found[j];
      if (!is_ossf(leptons[a], leptons[b]))
        continue;
      auto first = leptons[a].reconstructed + leptons[b].reconstructed;
      for (size_t k = i + 1; k < found.size(); ++k)
        for (size_t l = k + 1; l < found.size(); ++l) {
          const int c = found[k], d = found[l];
          if (c == b || d == b || !is_ossf(leptons[c], leptons[d]))
            continue;
          auto second = leptons[c].reconstructed + leptons[d].reconstructed;
          double high = std::max(first.mass(), second.mass()),
                 low = std::min(first.mass(), second.mass());
          if (low < 10 || high < 70 || high > 100)
            continue;
          PairingChoice candidate;
          candidate.has_pairing = true;
          candidate.lepton_indices = {{a, b, c, d}};
          candidate.z1 = first.mass() > second.mass() ? first : second;
          candidate.z2 = first.mass() > second.mass() ? second : first;
          candidate.four_lepton = first + second;
          for (int n = 0; n < 4; ++n) {
            const auto &lep = leptons[candidate.lepton_indices[n]];
            candidate.scalar_pt_sum += lep.reconstructed.pt();
            candidate.pairing_source_indices[n] = lep.source_index;
          }
          candidate.sorted_source_indices = candidate.pairing_source_indices;
          std::sort(candidate.sorted_source_indices.begin(),
                    candidate.sorted_source_indices.end());
          if (pairing_is_better(candidate, best))
            best = candidate;
        }
    }
  return best;
}

void analyze(const std::string &name, uint64_t seed, const std::string &outname,
             const std::string &index_file = "",
             double cone = kIsolationDeltaR, double minimum_pt = kLeptonPtMinGeV,
             Long64_t first = 0, Long64_t stop = -1) {
  TFile file(name.c_str(), "READ");
  auto *tree = dynamic_cast<TTree *>(file.Get("Data"));
  if (!tree)
    throw std::runtime_error("missing HwSim Data tree");
  if (stop == -1) stop = tree->GetEntries();
  if (first < 0 || first >= stop || stop > tree->GetEntries())
    throw std::runtime_error("invalid half-open range of source entries");
  static double objects[8][kMaxParticles];
  int count = 0;
  double weight = 0;
  tree->SetBranchStatus("*", 0);
  for (auto key : {"numparticles", "objects", "evweight"}) {
    if (!tree->GetBranch(key))
      throw std::runtime_error(std::string("missing branch ") + key);
    tree->SetBranchStatus(key, 1);
  }

  tree->SetBranchAddress("numparticles", &count);
  tree->SetBranchAddress("objects", objects);
  tree->SetBranchAddress("evweight", &weight);
  // The archived SSC and GEM selections share the same four single-lepton cuts.
  // A source with fewer than four baseline leptons has exactly zero GEM
  // acceptance.
  std::unique_ptr<TFile> index_handle;
  TTree *index = nullptr;
  Long64_t source_index = -1;
  std::map<Long64_t, ArchivedCandidate> cached;
  int accepted_count = -1;
  double saved_weight = 0;
  if (!index_file.empty()) {
    index_handle.reset(TFile::Open(index_file.c_str(), "READ"));
    index = index_handle
                ? dynamic_cast<TTree *>(index_handle->Get("SourceEvents"))
                : nullptr;
    if (!index || index->GetEntries() != tree->GetEntries())
      throw std::runtime_error("incompatible archived source events");
    index->SetBranchStatus("*", 0);
    for (auto key :
         {"source_index", "accepted_lepton_count", "generator_weight"}) {
      if (!index->GetBranch(key))
        throw std::runtime_error("missing source-index branch");
      index->SetBranchStatus(key, 1);
    }
    index->SetBranchAddress("source_index", &source_index);
    index->SetBranchAddress("accepted_lepton_count", &accepted_count);
    index->SetBranchAddress("generator_weight", &saved_weight);
    auto *hypotheses = dynamic_cast<TTree *>(index_handle->Get("FourLepton"));
    if (!hypotheses)
      throw std::runtime_error("missing archived FourLepton tree");
    cached = archived_candidates(*hypotheses);
  }
  Config config;
  config.response_profile = ResponseProfile::Ssc;
  config.seed = seed;
  Diagnostics diagnostics;
  std::ofstream output(outname);
  if (!output)
    throw std::runtime_error("cannot open output");
  output << std::setprecision(17)
         << "source,channel,mass_gev,generator_weight,response_probability\n";
  double sumw = 0, sumw2 = 0;
  std::array<double, 5> stages{};
  for (Long64_t entry = first; entry < stop; ++entry) {
    if (index) {
      if (index->GetEntry(entry) <= 0 || entry != source_index ||
          accepted_count < 0 || !std::isfinite(saved_weight))
        throw std::runtime_error("invalid archived source index");
      if (accepted_count == 4) {
        auto it = cached.find(entry);
        if (it == cached.end())
          throw std::runtime_error(
              "missing reconstructed hypothesis for four isolated leptons");
        const auto &candidate = it->second;
        if (candidate.definitive) {
          sumw += saved_weight;
          sumw2 += saved_weight * saved_weight;
          stages[2] += saved_weight;
          if (candidate.passes) {
            stages[3] += saved_weight;
            const double pr = candidate.probability *
                              trigger_efficiency(candidate.channel, config);
            stages[4] += saved_weight * pr;
            output << entry << ',' << candidate.channel << ',' << candidate.mass
                   << ',' << saved_weight << ',' << pr << '\n';
          }
          continue;
        }
      }
      if (accepted_count < 4) {
        sumw += saved_weight;
        sumw2 += saved_weight * saved_weight;
        continue;
      }
    }
    // Validate the variable-length branch before reading its particle arrays.
    const auto local = tree->LoadTree(entry);
    if (local < 0 || tree->GetBranch("numparticles")->GetEntry(local) <= 0 || count < 0 ||
        count > kMaxParticles || tree->GetEntry(entry) <= 0 ||
        !std::isfinite(weight))
      throw std::runtime_error("invalid input event");
    if (index && saved_weight != weight)
      throw std::runtime_error("source provenance mismatch");
    sumw += weight;
    sumw2 += weight * weight;
    std::vector<Particle> particles;
    particles.reserve(count);
    for (int i = 0; i < count; ++i) {
      auto p = from_array(objects, i);
      if (!finite_four_vector(p) || !std::isfinite(objects[4][i]))
        throw std::runtime_error("invalid particle");
      particles.push_back({p, int(std::lround(objects[4][i])), i});
    }
    auto leptons = response_leptons(particles, config, entry, diagnostics);
    if (cone != kIsolationDeltaR) {
      // Recalculate only the cone. Use the same reconstructed momenta,
      // calorimetric ET threshold and dressing assignment on each collision.
      for (auto &lepton : leptons) {
        double iso = 0.;
        for (const auto &p : particles) {
          if (p.source_index == lepton.source_index || is_neutrino(p.pdg_id) ||
              p.p4.transverse_energy() <= kIsolationConstituentEtMinGeV)
            continue;
          if (std::find(lepton.dressed_photon_indices.begin(),
                        lepton.dressed_photon_indices.end(),
                        p.source_index) != lepton.dressed_photon_indices.end())
            continue;
          if (delta_r(lepton.reconstructed, p.p4) < cone)
            iso += p.p4.transverse_energy();
        }
        lepton.isolation_et = iso;
      }
    }
    std::vector<int> good;
    int in_kinematics = 0, outside_crack = 0;
    for (size_t i = 0; i < leptons.size(); ++i) {
      if (leptons[i].reconstructed.pt() <= minimum_pt ||
          std::abs(leptons[i].reconstructed.eta()) >= kLeptonEtaMax)
        continue;
      ++in_kinematics;
      if (!passes_electron_crack_acceptance(leptons[i], config))
        continue;
      ++outside_crack;
      if (passes_isolation(leptons[i], config))
        good.push_back(int(i));
    }
    if (index && good.size() != size_t(accepted_count))
      throw std::runtime_error("single-lepton selections differ");
    if (in_kinematics >= 4)
      stages[0] += weight;
    if (outside_crack >= 4)
      stages[1] += weight;
    if (good.size() >= 4)
      stages[2] += weight;
    if (good.size() < 4)
      continue;
    if (good.size() > 16)
      throw std::runtime_error(
          "too many fiducial leptons for exact ID marginalisation");
    if (gem_pair(leptons, good).has_pairing)
      stages[3] += weight;
    // Only leptons passing isolation and acceptance can affect the choice of
    // quadruplet.
    std::map<std::pair<int, double>, double> outcomes;
    for (unsigned mask = 0; mask < (1u << good.size()); ++mask) {
      if (__builtin_popcount(mask) < 4)
        continue;
      double probability = 1.;
      std::vector<int> detected;
      for (size_t i = 0; i < good.size(); ++i) {
        const double efficiency = leptons[good[i]].efficiency;
        if (mask & (1u << i)) {
          detected.push_back(good[i]);
          probability *= efficiency;
        } else
          probability *= 1. - efficiency;
      }
      auto pair = gem_pair(leptons, detected);
      if (!pair.has_pairing)
        continue;
      int channel = classify_channel(pair.lepton_indices, leptons);
      outcomes[{channel, pair.four_lepton.mass()}] +=
          probability * trigger_efficiency(channel, config);
    }
    for (const auto &item : outcomes) {
      stages[4] += weight * item.second;
      output << entry << ',' << item.first.first << ',' << item.first.second
             << ',' << weight << ',' << item.second << '\n';
    }
  }
  if (!output.good())
    throw std::runtime_error("output incomplete");
  std::cout << std::setprecision(17) << "{\"entries\":" << stop - first
            << ",\"first\":" << first << ",\"stop\":" << stop
            << ",\"sumw\":" << sumw << ",\"sumw2\":" << sumw2
            << ",\"cutflow_sumw\":[";
  for (size_t i = 0; i < stages.size(); ++i) {
    if (i)
      std::cout << ',';
    if (index && i < 2)
      std::cout << "null";
    else
      std::cout << stages[i];
  }
  std::cout << "]}\n";
}
} // namespace

#ifndef SSC_GEM_CUTFLOW_LIBRARY
int main(int argc, char **argv) {
  if (argc < 4 || argc > 7) {
    std::cerr << "usage: gem_cutflow shower.root seed selected.csv "
                 "[original_ssc_analysis.root | --cone R | --min-pt GeV | --range first stop]\n";
    return 2;
  }
  try {
    if (argc == 7) {
      if (std::string(argv[4]) != "--range") return 2;
      analyze(argv[1], std::stoull(argv[2]), argv[3], "",
              kIsolationDeltaR, kLeptonPtMinGeV,
              std::stoll(argv[5]), std::stoll(argv[6]));
      return 0;
    }
    const std::string option=argc==6?argv[4]:"";
    if (argc == 6 && option != "--cone" && option != "--min-pt")
      return 2;
    double cone = option == "--cone" ? std::stod(argv[5]) : kIsolationDeltaR;
    double pt=option=="--min-pt"?std::stod(argv[5]):kLeptonPtMinGeV;
    if (!(pt>0 && pt<100)) throw std::runtime_error("invalid lepton threshold");
    if (!(cone > 0 && cone < 2))
      throw std::runtime_error("invalid isolation radius");
    analyze(argv[1], std::stoull(argv[2]), argv[3], argc == 5 ? argv[4] : "",
            cone, pt);
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
#endif
