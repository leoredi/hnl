#include "Pythia8/Pythia.h"

#include "Resonance.hh"
#include "PhysicsInputs.hh"
#include "pythia.hh"

namespace hnl {

Resonance::Resonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_, int id) :
    neutrino_coupling(neutrino_coupling_) {
    set_physics_inputs(pythia); // before the SM lifetime is read
    initBasic(id);
    particlePtr = pythia.particleData.particleDataEntryPtr(idRes);
    tau0_sm = particlePtr->tau0();
    width_sm = particlePtr->mWidth();
}

bool Resonance::init(Pythia8::Info* infoPtrIn) {
    sum = 0.;
    if (!ResonanceWidths::init(infoPtrIn)) return false;
    // init() adds up all channels, also those open only for the antiparticle
    double width = (tau0_sm > 0. ? tau_to_Gamma(tau0_sm) : width_sm) + sum;
    particlePtr->rescaleBR(particlePtr->mWidth() / width);
    particlePtr->setMWidth(width, false);
    particlePtr->setTau0(Gamma_to_tau(width));
    return true;
}

bool Resonance::initBSM() {
    particlePtr->setTau0(tau0_sm); // the previous init() has changed them
    particlePtr->setMWidth(width_sm);
    if (particlePtr->mWidth() == 0. || particlePtr->tau0() > 0.) particlePtr->setMWidth(tau_to_Gamma(particlePtr->tau0()));
    else if (particlePtr->mWidth() > 0. || particlePtr->tau0() == 0.) particlePtr->setTau0(Gamma_to_tau(particlePtr->mWidth()));
    else warn("neither lifetime nor width for", idRes);
    particlePtr->setIsResonance(false);
    particlePtr->setMayDecay(true);
    return true;
}

bool Resonance::allowCalc() {
    if (channels_added) return true; // init() runs in the constructor of Pythia's resonance list and in pythia.init()
    add_channels();
    // a Dirac HNL has an antiparticle (NeutrinoResonance), Nbar where the HNL carries lepton number -1: Lambda_b ->
    // Lambda_c l- Nbar, tau- -> nu_tau l- Nbar, J/psi -> Nbar nu; Pythia conjugates the products for antiparticles, e.g.
    // anti-B0 -> D+ l- Nbar
    for_each(*particlePtr, [this](Pythia8::DecayChannel& channel) {
        int L = lepton_number(idRes), pos = -1; // L: lepton number of the HNL at pos
        for (int i = 0; i < channel.multiplicity(); ++i) {
            if (is_heavy_neutral_lepton(channel.product(i))) pos = i;
            L -= lepton_number(channel.product(i));
        }
        if (pos >= 0 && L == -1 && particleDataPtr->hasAnti(channel.product(pos))) channel.product(pos, -channel.product(pos));
    });
    channels_added = true;
    return true;
}

void Resonance::calcWidth(bool) {
    auto const& channel = particlePtr->channel(iChannel);
    if (!has_neutrino(channel)) { // SM channel, keeps its width
        widNow = GammaRes * channel.bRatio();
        return;
    }
    widNow = hnl_width(channel);
    sum += widNow;
}

}
