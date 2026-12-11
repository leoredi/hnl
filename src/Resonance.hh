#pragma once

#include <functional>

#include "Pythia8/ResonanceWidths.h"

namespace Pythia8 {
class Pythia;
}

namespace hnl {

// |U|^2 of the mixing of an HNL (id_heavy) with a light neutrino (id_light), e.g. neutrino_coupling() or mixing() of id.hh
using Coupling = std::function<double (int id_heavy, int id_light)>;

// A parent of HNLs (meson, baryon or tau) whose SM decay table gets HNL channels. Its width is the SM width (from the
// lifetime, else from Pythia's width) plus that of the HNL channels; the SM channels keep their widths, and the channels
// open for the particle add up to one, as in Pythia (which lists some decays separately for particle and antiparticle,
// onMode 2 and 3). Subclasses add the HNL channels and give their widths.
struct Resonance : public Pythia8::ResonanceWidths {
    Resonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_, int id);
    bool init(Pythia8::Info* infoPtrIn) override;
protected:
    bool initBSM() override;
    bool allowCalc() override;
    void calcWidth(bool called_from_init = false) override;
    // adds the HNL channels to the decay table; called once
    virtual void add_channels() = 0;
    // width of an HNL channel; Pythia has set the members of the channel (id1Abs, mult, mf1, mr1, ...) for it
    virtual double hnl_width(Pythia8::DecayChannel const& channel) = 0;
    Coupling neutrino_coupling;
    Pythia8::ParticleDataEntryPtr particlePtr; // the base class only keeps a weak_ptr
private:
    double tau0_sm;
    double width_sm;
    double sum = 0.; // of the HNL widths
    bool channels_added = false;
};

}
