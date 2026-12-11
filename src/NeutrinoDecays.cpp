#include <cmath>

#include "Pythia8/Basics.h"

#include "NeutrinoDecays.hh"
#include "id.hh"
#include "util/io.hh"
#include "util/math.hh"

namespace hnl {

double lepton_tensor(Pythia8::Vec4 const& h, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b) {
    return 2. * (k_a * h) * (k_b * h) - (h * h) * (k_a * k_b);
}

double vector_lepton_tensor(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b) {
    double result = 0.;
    for (auto e : {Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)}) {
        e.bst(p, p.mCalc()); // sum_e e^mu e^nu = -g^mu nu + p^mu p^nu / m^2
        result += lepton_tensor(e, k_a, k_b);
    }
    return result;
}

Pythia8::Vec4 gradient(std::function<double(Pythia8::Vec4 const&)> const& f) {
    return Pythia8::Vec4(-f(Pythia8::Vec4(1., 0., 0., 0.)), -f(Pythia8::Vec4(0., 1., 0., 0.)), -f(Pythia8::Vec4(0., 0., 1., 0.)), f(Pythia8::Vec4(0., 0., 0., 1.)));
}

Pythia8::Vec4 polarisation(Pythia8::Vec4 const& J, Pythia8::Vec4 const& k_N, int L) {
    double J_k = J * k_N;
    if (J_k <= 0.) return Pythia8::Vec4();
    double m_N = k_N.mCalc();
    auto s = double(L) * (m_N / J_k * J - k_N / m_N);
    double length2 = - s.m2Calc(); // at most one, up to rounding
    if (length2 > 1.) s /= std::sqrt(length2);
    return s;
}

NeutrinoChannel neutrino_channel(Pythia8::DecayChannel const& channel) {
    int size = channel.multiplicity(), leptons = 0, neutrinos = 0;
    for (int pos = 0; pos < size; ++pos) {
        int id = std::abs(channel.product(pos));
        if (is_quark(id)) return NeutrinoChannel::quarks;
        if (is_lepton(id)) ++leptons;
        if (is_light_neutrino(id)) ++neutrinos;
    }
    if (size == 2 && leptons == 1 && !is_lepton(std::abs(channel.product(1)))) { // l or nu, then the meson
        bool vector = std::abs(channel.product(1)) % 10 == 3; // 2 J + 1 = 3, also a_1
        if (neutrinos == 1) return vector ? NeutrinoChannel::neutrino_vector : NeutrinoChannel::neutrino_pseudoscalar;
        return vector ? NeutrinoChannel::lepton_vector : NeutrinoChannel::lepton_pseudoscalar;
    }
    if (size == 3 && leptons == 3) {
        if (channel.meMode() == 94) return NeutrinoChannel::leptons;
        if (neutrinos == 3) return NeutrinoChannel::neutrinos;
        if (neutrinos == 1) return NeutrinoChannel::neutrino_leptons;
    }
    return NeutrinoChannel::unknown;
}

NeutrinoDecays::NeutrinoDecays(Pythia8::ParticleData* particle_data_, Pythia8::Rndm* rndm_) : particle_data(particle_data_), rndm(rndm_) {}

bool NeutrinoDecays::handles(NeutrinoChannel channel) const {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : case NeutrinoChannel::leptons : return true;
        default : return false; // l V, nu V0 (isotropic V), nu l l, 3 nu (phase space) and quarks are decayed by Pythia
    }
}

bool NeutrinoDecays::decay(int id, Pythia8::DecayChannel const& channel, double m_N, Pythia8::Vec4 const& s, Products& products) {
    auto kind = neutrino_channel(channel);
    if (!handles(kind)) return false;
    products = Products();
    for (int pos = 0; pos < channel.multiplicity(); ++pos) {
        int product = channel.product(pos);
        products.ids.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product); // as Pythia, for an HNL with antiparticle
        products.mothers.push_back(0);
    }
    if (!generate(kind, m_N, products)) return false;
    if (s.pAbs2() <= 0.) return true; // unpolarised
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    auto generated = products.momenta;
    for (int tries = 0; tries < 1000; ++tries) {
        double psi = 2. * M_PI * rndm->flat(), theta = std::acos(2. * rndm->flat() - 1.), phi = 2. * M_PI * rndm->flat();
        for (std::size_t pos = 0; pos < generated.size(); ++pos) { // uniform in SO(3): about z, then z -> (theta, phi)
            products.momenta[pos] = generated[pos];
            products.momenta[pos].rot(0., psi);
            products.momenta[pos].rot(theta, phi);
        }
        double plus = matrix_element(kind, products, k_N, s), minus = matrix_element(kind, products, k_N, -1. * s);
        if (plus + minus <= 0. || plus > (plus + minus) * rndm->flat()) return true;
    }
    warn("NeutrinoDecays: no orientation accepted for", products.ids);
    return true;
}

double NeutrinoDecays::matrix_element(NeutrinoChannel channel, Products const& products, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const {
    int L = 0; // +1: the HNL decays like a neutrino (N -> l- X+, nu X), -1 like an antineutrino
    for (auto id : products.ids) L += lepton_number(id);
    auto k = k_N - double(L) * k_N.mCalc() * s;
    auto const& momenta = products.momenta;
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : // [ubar_l p_P (1 - gamma_5) u_N]
            return lepton_tensor(momenta[1], momenta[0], k);
        case NeutrinoChannel::leptons : // l'+ nu_l' l-: [ubar_l gamma^mu P_L u_N][ubar_nu gamma_mu P_L v_l'], as muon decay
            return (k * momenta[0]) * (momenta[1] * momenta[2]);
        default : warn("NeutrinoDecays: no matrix element for", products.ids);
    }
    return 0.;
}

bool NeutrinoDecays::generate(NeutrinoChannel channel, double m_N, Products& products) {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : return two_body(m_N, products);
        case NeutrinoChannel::leptons : return charged_current_leptons(m_N, products);
        default : return false;
    }
}

bool NeutrinoDecays::two_body(double m_N, Products& products) {
    for (int tries = 0; tries < 10; ++tries) {
        double m_1 = particle_data->mSel(products.ids[0]), m_2 = particle_data->mSel(products.ids[1]);
        if (m_N <= m_1 + m_2) continue;
        auto [k_1, k_2] = rndm->phaseSpace2(m_N, m_1, m_2);
        products.masses = {m_1, m_2};
        products.momenta = {k_1, k_2};
        return true;
    }
    return false;
}

// m_23 with the phase-space weight p_1 p_23, isotropic two-body decays, then (k_N k_1)(k_2 k_3) =
// (m_N^2 + m_1^2 - m_23^2)(m_23^2 - m_2^2 - m_3^2) / 4 <= (m_N^2 + m_1^2)^2 / 16
bool NeutrinoDecays::charged_current_leptons(double m_N, Products& products) {
    double m_1 = particle_data->mSel(products.ids[0]), m_2 = particle_data->mSel(products.ids[1]), m_3 = particle_data->mSel(products.ids[2]);
    if (m_N <= m_1 + m_2 + m_3) return false;
    double low = m_2 + m_3, high = m_N - m_1;
    auto momentum = [](double m, double m_a, double m_b) { return std::sqrt(std::max(0., kallen(sqr(m), sqr(m_a), sqr(m_b)))) / (2. * m); };
    double phase_space_max = momentum(m_N, m_1, low) * momentum(high, m_2, m_3);
    double max = sqr(sqr(m_N) + sqr(m_1)) / 16.;
    for (int tries = 0; tries < 100000; ++tries) {
        double m_23 = low + (high - low) * rndm->flat();
        if (momentum(m_N, m_1, m_23) * momentum(m_23, m_2, m_3) < phase_space_max * rndm->flat()) continue;
        auto [k_2, k_3] = rndm->phaseSpace2(m_23, m_2, m_3);
        auto [k_1, k_23] = rndm->phaseSpace2(m_N, m_1, m_23);
        k_2.bst(k_23, m_23);
        k_3.bst(k_23, m_23);
        double weight = m_N * k_1.e() * (k_2 * k_3);
        if (weight > max) warn("NeutrinoDecays: weight", weight, "above maximum", max, "for", products.ids);
        if (weight < max * rndm->flat()) continue;
        products.masses = {m_1, m_2, m_3};
        products.momenta = {k_1, k_2, k_3};
        return true;
    }
    return false;
}

}
