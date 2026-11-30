// Evaluate the same stable-particle response used for the seven historical signal modes.
#define GEM_SELECTION_HELPERS_ONLY
#include "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"

extern "C" int bbh_response(const double* input, size_t count, unsigned seed, unsigned event, double* out) {
  std::vector<RawParticle> stable;
  std::vector<double> charges;
  std::vector<TaggedEM> photons;
  for (size_t i = 0; i < count; ++i) {
    const double* row = input + 8*i;
    const FourVector p{row[0],row[1],row[2],row[3]};
    const int pdg = std::abs(static_cast<int>(row[4]));
    stable.push_back({p,pdg,p.pt(),p.eta(),p.phi()});
    charges.push_back(row[5]);
    if (row[6]) {
      const auto reco=smear_em(p,true,object_seed(seed,event,90U,static_cast<unsigned>(row[7])));
      if (in_em_fiducial(reco,2.5)) photons.push_back({static_cast<int>(i),22,reco});
    }
  }
  if (photons.size()!=2) return 0;
  const auto a=photons[0].reco, b=photons[1].reco, pair=a+b;
  const double mass=pair.mass();
  const double cosine=std::abs(2*a.pt()*b.pt()*std::sinh(a.eta()-b.eta())/(mass*std::hypot(mass,pair.pt())));
  if (!std::isfinite(cosine) || cosine>1.000001) return -1;
  out[0]=mass;out[1]=cosine;out[2]=a.pt();out[3]=b.pt();
  bool cluster=true;
  for (size_t j=0; j<2; ++j) {
    const auto g=photons[j];
    const auto f=compute(stable,charges,g,.45,true);
    const auto& p=stable[g.index];
    const double et=p.p.e/std::cosh(locate(p.eta,p.phi,true).eta);
    out[4+j]=f.cell_iso_et;
    cluster=cluster && .95*et+f.core3_em_et>.90*(et+f.core_em_et)
                    && f.core_had_et<.10*(et+f.core_em_et) && f.extra_track_pt<=1.;
  }
  out[6]=cluster;
  return 1;
}
