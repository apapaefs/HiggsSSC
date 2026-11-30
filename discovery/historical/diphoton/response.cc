// Measure GEM calorimeter isolation on the two direct Higgs daughters, with
// inclusive associated-particle decays. Reuse the published project response.
#define GEM_SELECTION_HELPERS_ONLY
#include "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"

int main(int argc, char** argv) {
  if (argc != 4) throw std::invalid_argument("response shower.root rows.csv response-seed");
  const auto seed = std::stoul(argv[3]);
  TFile input(argv[1], "READ");
  auto* tree = dynamic_cast<TTree*>(input.Get("Data"));
  if (!tree) throw std::runtime_error("Missing shower Data tree");
  tree->SetBranchStatus("*", 0);
  Graph graph;
  int n = 0;
  static double particles[8][10000];
  double weight = 0.;
  read(tree, "objects", particles);
  read(tree, "numparticles", &n);
  read(tree, "evweight", &weight);
  read(tree, "truthObject", &graph.object);
  read(tree, "truthPdg", &graph.pdg);
  read(tree, "truthParents", &graph.parents);
  read(tree, "truthParentOffsets", &graph.offsets);
  read(tree, "truthPrevious", &graph.previous);
  std::ofstream out(argv[2]);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out << std::setprecision(12) << "weight,mass,abscos,pt1,pt2,iso1,iso2,cluster\n";
  for (Long64_t event = 0; event < tree->GetEntries(); ++event) {
    if (tree->GetEntry(event) <= 0 || n < 0 || n > 10000 || n != int(graph.object->size()))
      throw std::runtime_error("Corrupt event");
    std::vector<RawParticle> stable;
    std::vector<double> charge;
    std::vector<TaggedEM> photons;
    for (int i = 0; i < n; ++i) {
      const int id = std::abs(int(particles[4][i]));
      const FourVector p{particles[1][i], particles[2][i], particles[3][i], particles[0][i]};
      stable.push_back({p, id, p.pt(), p.eta(), p.phi()});
      charge.push_back(particles[5][i]);
      if (id != 22 || !graph.parent_is(graph.first_parents(graph.object->at(i)), 25)) continue;
      const auto reco = smear_em(p, true, object_seed(seed, event, 90U, i));
      if (in_em_fiducial(reco, 2.5)) photons.push_back({i, id, reco});
    }
    if (photons.size() != 2) {
      out << weight << ",0,0,0,0,0,0,0\n";
      continue;
    }
    const auto& a = photons[0].reco;
    const auto& b = photons[1].reco;
    const auto pair = a + b;
    const auto mass = pair.mass();
    const auto cstar = std::abs(2*a.pt()*b.pt()*std::sinh(a.eta()-b.eta()) /
                                (mass*std::hypot(mass,pair.pt())));
    if (!std::isfinite(cstar) || cstar > 1.000001) throw std::runtime_error("Invalid photon angle");
    double activity[2];
    bool cluster = true;
    for (size_t j = 0; j < photons.size(); ++j) {
      const auto& g = photons[j];
      const auto f = compute(stable, charge, g, .45, true);
      const auto& p = stable[g.index];
      const double et = p.p.e / std::cosh(locate(p.eta, p.phi, true).eta);
      activity[j] = f.cell_iso_et;
      cluster = cluster && (.95*et + f.core3_em_et > .90*(et + f.core_em_et))
                        && (f.core_had_et < .10*(et + f.core_em_et)) && (f.extra_track_pt <= 1.);
    }
    out << weight << ',' << mass << ',' << cstar << ',' << a.pt() << ','
        << b.pt() << ',' << activity[0] << ',' << activity[1] << ',' << cluster << '\n';
  }
}
