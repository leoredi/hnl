#pragma once

#include <functional>
#include "Pythia8/ResonanceWidths.h"
#include "Pythia8/StandardModel.h"
#include "Resonance.hh"
#include "ThreeBodyWidth.hh"

namespace Pythia8{
    class Pythia;
}

namespace hnl
{

// decay constant of a meson in the conventions of 1805.08567: f [GeV] of the pseudoscalars, g_V = f_V m_V [GeV^2] of the vectors
double decay_constant(int id);

// a meson with its HNL channels: two-body P -> N l and V -> N nu, three-body P -> M l N; widths of arXiv:1805.08567
struct MesonResonance : public Resonance {
    MesonResonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_, int id_from);
protected:
    bool initBSM() override;
    void initConstants() override;
    void add_channels() override;
    double hnl_width(Pythia8::DecayChannel const& channel) override;
private:
    bool can_two_body();
    bool can_three_body(int meson);
    void add_two_body();
    void add_three_body(int meson);
    std::vector<int> mesons();
    double CKM2(int id);
    double CKM2(int id_1, int id_2);
    MesonThreeBodyWidth three_body_width;
};

struct NeutrinoResonance : public Pythia8::ResonanceWidths {
    // majorana: also the charge conjugated decays, which doubles the width; otherwise only N -> l- X+ and N -> nu X, and N
    // has an antiparticle, made where the HNL carries lepton number -1 (Resonance)
    NeutrinoResonance(Pythia8::Pythia& pythia, Coupling const& coupling, double mass, int id, bool majorana_ = true);
    Pythia8::ParticleDataEntry & calculate_widths();
    // Pythia's ResonanceWidths::init() refuses masses below MASSMIN = 0.1 GeV; there the widths come from calculate_widths()
    bool init(Pythia8::Info* infoPtrIn) override;
protected:
    virtual bool initBSM() override;
    virtual bool allowCalc() override;
    virtual void initConstants() override;
    virtual void calcPreFac(bool called_from_init = false) override;
    virtual void calcWidth(bool called_from_init = false) override;
private:
    double get_mass(int id);
    void add_charge_conjugates();
    double CKM2(int up, int down);
    double NZ(int id2Abs);
    double Cf1(int neutrino, int fermion);
    double Cf2(int neutrino, int fermion);
    double correction_factor(int id);
    double coupling(int neutrino);
    double qcd_factor();
    double vector_current_kinematics(int meson, double m_l);
    double width_charged_meson(int lepton, int meson);
    double width_neutral_meson(int neutrino, int meson);
    double width_charged_fermions(int lepton, int up, int down);
    double width_neutral_fermions(int neutrino, int fermion);
    double width_invisible(int neutrino, int neutrino_2);
    double remainder_charged(int lepton, int up, int down);
    double remainder_neutral(int neutrino, int quark);
private:
    Coupling neutrino_coupling;
    NeutrinoThreeBodyWidth three_body_width;
    Pythia8::AlphaStrong alpha_strong;
    bool majorana;
    Pythia8::ParticleDataEntryPtr particlePtr; // the base class only keeps a weak_ptr
};

}
