// Properties that every HNL parent must have, checked for all parents and several HNL masses instead of for the cases in
// which a bug was found. Each of them caught a bug that a test of a single channel did not:
// - an HNL channel that is open has a width (pi+ -> pi0, D+ -> D0, K_L -> K+ l N had none, #26);
// - a parent that is its own antiparticle decays equally into charge-conjugate final states (K_L -> pi- l+ N without
//   pi+ l- N, #25; J/psi -> N nubar without N nu, #24);
// - the channels open for the particle add up to one, for the antiparticle as well, so that Pythia picks the HNL channels
//   as often as the event weights assume (#23);
// - a Dirac HNL conserves lepton number in production and decay (anti-B0 -> D+ mu- N -> mu- pi+ before it had an
//   antiparticle).
// Together with HNL_FATAL_WARNINGS (set by ctest) every fallback, such as "no form factors", fails these tests.

#include <cmath>
#include <map>
#include <set>
#include <memory>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"
#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "id.hh"
#include "parents.hh"
#include "pythia.hh"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

// the parents of write-hepmc and b-mesons, and the tau
std::vector<int> parents() {
    return hnl::all_parents();
}

// the HNL of the tests: nu_Rtau mixing with all three neutrinos, as the HNL of b-mesons and write-hepmc with x_e:x_mu:x_tau,
// so that every channel of it has a coupling; the channels of the other two HNLs have none
int const hnl_id = hnl::pdg::N_tau;

// Pythia with the HNL channels of one parent, |U_e|^2 = |U_mu|^2 = |U_tau|^2 = 1; the HNL is stable, or a Dirac HNL that
// decays (NeutrinoResonance), with the parent decaying through MesonDecays as in b-mesons
std::unique_ptr<Pythia8::Pythia> pythia_for(int parent, double m_N, bool dirac = false) {
    auto pythia = std::make_unique<Pythia8::Pythia>(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(*pythia);
    pythia->readString("Print:quiet = on");
    for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(*pythia, hnl, m_N);
    std::function<double (int, int)> coupling = hnl::mixing(hnl_id, 1., 1., 1.);
    if (dirac) pythia->addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(*pythia, coupling, m_N, hnl_id, false));
    hnl::add_hnl_channels(*pythia, coupling, parent);
    if (dirac) pythia->setDecayPtr(std::make_shared<hnl::MesonDecays>(*pythia, std::vector<int>{parent}));
    REQUIRE(pythia->init());
    return pythia;
}

double threshold(Pythia8::ParticleData& data, Pythia8::DecayChannel const& channel) {
    double sum = 0.;
    for (int i = 0; i < channel.multiplicity(); ++i) sum += data.m0(channel.product(i));
    return sum;
}

// the products of a channel, charge conjugated if conjugate, as a multiset
std::multiset<int> products(Pythia8::ParticleData& data, Pythia8::DecayChannel const& channel, bool conjugate) {
    std::multiset<int> result;
    for (int i = 0; i < channel.multiplicity(); ++i) {
        auto id = channel.product(i);
        result.insert(conjugate && data.hasAnti(id) ? -id : id);
    }
    return result;
}

bool has_product(Pythia8::DecayChannel const& channel, int id) {
    for (int i = 0; i < channel.multiplicity(); ++i) if (std::abs(channel.product(i)) == id) return true;
    return false;
}

// lepton number, the HNL counted as a neutrino
int lepton_number(int id) {
    return hnl::is_heavy_neutral_lepton(std::abs(id)) ? (id > 0 ? 1 : -1) : hnl::lepton_number(id);
}

bool open_for(Pythia8::DecayChannel const& channel, int sign) {
    return channel.onMode() == 1 || channel.onMode() == (sign > 0 ? 2 : 3);
}

std::vector<double> masses() {
    return {1e-4, 0.3, 1., 2.};
}

}

TEST_CASE("every HNL channel that is open has a width", "[invariants]") {
    for (int parent : parents()) for (double m_N : masses()) for (bool dirac : {false, true}) {
        INFO(parent << " at m_N = " << m_N << (dirac ? ", Dirac" : ""));
        auto pythia = pythia_for(parent, m_N, dirac);
        auto& data = pythia->particleData;
        auto const& entry = *data.particleDataEntryPtr(parent);
        for (int i = 0; i < entry.sizeChannels(); ++i) {
            auto const& channel = entry.channel(i);
            if (!has_product(channel, hnl_id) || threshold(data, channel) >= entry.m0()) continue;
            INFO("channel " << channel.product(0) << " " << channel.product(1) << " " << channel.product(2));
            CHECK(channel.bRatio() > 0.);
        }
    }
}

TEST_CASE("parents that are their own antiparticle decay equally into charge-conjugate HNL channels", "[invariants]") {
    for (int parent : parents()) for (double m_N : masses()) for (bool dirac : {false, true}) {
        Pythia8::Pythia probe(hnl::xml_dir(), false);
        if (probe.particleData.hasAnti(parent) || probe.particleData.m0(parent) <= m_N) continue;
        INFO(parent << " at m_N = " << m_N << (dirac ? ", Dirac" : ""));
        auto pythia = pythia_for(parent, m_N, dirac);
        auto& data = pythia->particleData;
        auto const& entry = *data.particleDataEntryPtr(parent);
        std::map<std::multiset<int>, double> ratio;
        for (int i = 0; i < entry.sizeChannels(); ++i) if (hnl::has_neutrino(entry.channel(i))) ratio[products(data, entry.channel(i), false)] += entry.channel(i).bRatio();
        CHECK(!ratio.empty());
        for (auto const& [final_state, br] : ratio) {
            std::multiset<int> conjugate;
            for (auto id : final_state) conjugate.insert(data.hasAnti(id) ? -id : id);
            INFO("final state starting with " << *final_state.begin() << ", BR " << br);
            REQUIRE(ratio.count(conjugate));
            CHECK_THAT(ratio[conjugate], WithinRel(br, 1e-9));
        }
    }
}

TEST_CASE("the channels open for particle and antiparticle add up to one", "[invariants]") {
    for (int parent : parents()) for (double m_N : masses()) {
        INFO(parent << " at m_N = " << m_N);
        auto pythia = pythia_for(parent, m_N);
        auto const& entry = *pythia->particleData.particleDataEntryPtr(parent);
        for (int sign : {1, -1}) {
            INFO("sign " << sign);
            double sum = 0.;
            for (int i = 0; i < entry.sizeChannels(); ++i) if (open_for(entry.channel(i), sign)) sum += entry.channel(i).bRatio();
            CHECK_THAT(sum, WithinRel(1., 1e-3)); // Pythia's onMode 2 and 3 channels of B0 and B+ differ by 1e-4
        }
    }
}

TEST_CASE("Pythia picks the HNL channels as often as their branching ratios, the event weights, say", "[invariants]") {
    for (int parent : parents()) {
        double m_N = 1.;
        Pythia8::Pythia probe(hnl::xml_dir(), false);
        if (probe.particleData.m0(parent) <= m_N) continue;
        INFO(parent);
        auto pythia = pythia_for(parent, m_N);
        auto& entry = *pythia->particleData.particleDataEntryPtr(parent);
        double expected = 0.; // the weight of b-mesons and write-hepmc: all HNL channels
        hnl::for_each(entry, [&](Pythia8::DecayChannel const& channel) {
            if (hnl::has_neutrino(channel)) expected += channel.bRatio();
        });
        if (expected <= 0.) continue;
        for (int sign : {1, -1}) {
            if (sign < 0 && !entry.hasAnti()) continue;
            INFO("sign " << sign);
            REQUIRE(entry.preparePick(sign * parent));
            int const picks = 200000;
            int hnl = 0;
            for (int pick = 0; pick < picks; ++pick) if (hnl::has_neutrino(entry.pickChannel())) ++hnl;
            double sigma = std::sqrt(expected * (1. - expected) / picks);
            CHECK_THAT(double(hnl) / picks, WithinAbs(expected, 5. * sigma + 1e-6));
        }
    }
}

TEST_CASE("a Dirac HNL conserves lepton number in production and decay, a Majorana HNL has no antiparticle", "[invariants]") {
    Pythia8::Pythia probe(hnl::xml_dir(), false);
    for (int parent : parents()) for (double m_N : {0.1, 1., 2.5}) {
        if (probe.particleData.m0(parent) <= m_N) continue;
        INFO(parent << " at m_N = " << m_N);
        auto majorana = pythia_for(parent, m_N);
        CHECK(!majorana->particleData.hasAnti(hnl_id));
        hnl::for_each(*majorana->particleData.particleDataEntryPtr(parent), [](Pythia8::DecayChannel const& channel) {
            for (int i = 0; i < channel.multiplicity(); ++i) CHECK(channel.product(i) != -hnl_id);
        });

        auto pythia = pythia_for(parent, m_N, true);
        auto& data = pythia->particleData;
        REQUIRE(data.hasAnti(hnl_id));
        auto& entry = *data.particleDataEntryPtr(parent);
        double ratio = 0.; // into HNLs; the other channels are switched off
        hnl::for_each(entry, [&](Pythia8::DecayChannel& channel) {
            if (!hnl::has_neutrino(channel)) channel.onMode(0);
            else if (channel.bRatio() > 0.) {
                ratio += channel.bRatio();
                int L = 0;
                for (int i = 0; i < channel.multiplicity(); ++i) L += lepton_number(channel.product(i));
                INFO("channel " << channel.product(0) << " " << channel.product(1) << " " << channel.product(2));
                CHECK(L == lepton_number(parent));
            }
        });
        hnl::for_each(*data.particleDataEntryPtr(hnl_id), [](Pythia8::DecayChannel const& channel) {
            int L = 0;
            for (int i = 0; i < channel.multiplicity(); ++i) L += lepton_number(channel.product(i));
            CHECK(L == 1);
        });
        if (ratio <= 0.) continue;
        for (int sign : {1, -1}) {
            if (sign < 0 && !entry.hasAnti()) continue;
            INFO("sign " << sign);
            int decayed = 0;
            for (int event = 0; event < 100; ++event) {
                pythia->event.reset();
                pythia->event.append(sign * parent, 1, 0, 0, 0., 0., 0., entry.m0(), entry.m0());
                if (!pythia->next()) continue;
                ++decayed;
                int L = 0, hnls = 0;
                for (int i = 0; i < pythia->event.size(); ++i) {
                    auto const& particle = pythia->event[i];
                    if (particle.idAbs() == hnl_id) ++hnls;
                    if (particle.isFinal()) L += lepton_number(particle.id());
                }
                CHECK(hnls == 1);
                CHECK(L == lepton_number(sign * parent));
            }
            CHECK(decayed > 90);
        }
    }
}
