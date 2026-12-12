#pragma once

#include <map>
#include <tuple>

#include "Pythia8/ParticleDecays.h"
#include "NeutrinoDecays.hh"
#include "ThreeBodyWidth.hh"

namespace Pythia8{
    class Pythia;
}

namespace hnl
{

// Meson (and Lambda_b) decays into HNLs with the matrix element instead of phase space, and the decays of the HNLs with
// the polarisation they have from these decays (NeutrinoDecays.hh).
// The HNL channels stay in the decay tables: the channel is picked here as Pythia would, SM channels go back to Pythia,
// and so do the HNL channels without a matrix element for a polarised HNL (Pythia then picks among those only).
struct MesonDecays : public Pythia8::DecayHandler {
    MesonDecays(Pythia8::Pythia& pythia, std::vector<int> const& mesons_);
    bool decay(std::vector<int>& ids, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const&) override;
    // the HNLs, which Pythia sends here first; their products as a chain (mothers)
    bool chainDecay(std::vector<int>& ids, std::vector<int>& mothers, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) override;
    // the mesons, and the HNLs if hnl_spin
    std::vector<int> handledParticles() override;
    // the HNLs decay here with their spin; set before Pythia::init(). Otherwise Pythia decays them, isotropically.
    bool hnl_spin = true;
    // polarisation four-vector (in the frame of the event) of the HNL in line `line`, from its production as it is in the
    // event: mother and the other daughters of the mother. Zero if the production is not one of ours (particle gun, ...).
    Pythia8::Vec4 polarisation(Pythia8::Event const& event, int line);
    // lepton number with which the HNL in line `line` is created: +1 like a neutrino (B0 -> D- mu+ N), -1 like an
    // antineutrino (anti-B0 -> D+ mu- N); 0 if its mother is not one of ours
    int production_lepton_number(Pythia8::Event const& event, int line);
    // event line of a meson that has to decay into HNLs (0: none)
    int forced = 0;
    // all tau leptons decay into HNLs (needs TauResonance and 15 among the handled particles)
    bool force_tau = false;
    // |M|^2 / (4 G_F^2 |V|^2 |U|^2) of meson(p) -> daughter(p_to) lepton(k_l) N(k_N)
    double matrix_element(int id_from, int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);
    // density in (q2, cos_theta, phi) at rest; sets the momenta
    double weight(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, double q2, double cos_theta, double phi, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N);
    // meson at rest -> daughter, lepton and N, distributed according to the matrix element
    bool three_body(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N);
private:
    void restore();
    // tau at rest -> N h, N l nubar_l or nu_tau l N (products as in the decay table), with the V-A matrix element
    bool tau_decay(std::vector<int> const& products, double m_tau, std::vector<double>& product_masses, std::vector<Pythia8::Vec4>& product_momenta);
    Pythia8::ParticleData* particle_data;
    Pythia8::Rndm* rndm;
    std::vector<int> mesons;
    MesonThreeBodyWidth three_body_width;
    NeutrinoDecays neutrino_decays;
    std::map<std::tuple<int, int, int, int, int>, double> max_weight;
    std::vector<std::tuple<Pythia8::ParticleDataEntryPtr, int, int>> switched_off;
};

}
