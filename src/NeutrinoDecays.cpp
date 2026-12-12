#include <algorithm>
#include <cmath>
#include <numeric>

#include "Pythia8/Basics.h"

#include "NeutrinoDecays.hh"
#include "id.hh"
#include "util/io.hh"
#include "util/math.hh"

namespace hnl {

namespace {

// momentum of the products of m -> m_a m_b at rest
double momentum(double m, double m_a, double m_b) {
    return std::sqrt(std::max(0., kallen(sqr(m), sqr(m_a), sqr(m_b)))) / (2. * m);
}

// p-wave Breit-Wigner of V -> P_1 P_2 with the running width, one at s = 0 (HelicityMatrixElement::pBreitWigner)
std::complex<double> breit_wigner(double s, double m, double width, double m_1, double m_2) {
    double running = width * sqr(m) / std::sqrt(s) * cube(momentum(std::sqrt(s), m_1, m_2) / momentum(m, m_1, m_2));
    return sqr(m) / std::complex<double>(sqr(m) - s, - running);
}

}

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

std::complex<double> vector_form_factor(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2) {
    std::vector<std::tuple<double, double, std::complex<double>>> excitations; // mass, width, weight relative to the V
    if (is_rho(std::abs(id))) excitations = {{1.408, 0.502, -0.167}, {1.700, 0.235, 0.050}}; // HMETau2TwoMesonsViaVector
    if (is_K_star(std::abs(id))) excitations = {{1.414, 0.232, std::polar(0.075, 1.4399)}}; // HMETau2TwoMesonsViaVectorScalar
    std::complex<double> sum = breit_wigner(s, particle_data.m0(id), particle_data.mWidth(id), m_1, m_2), norm = 1.;
    for (auto [m, width, weight] : excitations) {
        sum += weight * breit_wigner(s, m, width, m_1, m_2);
        norm += weight;
    }
    return sum / norm;
}

double vector_spectral_function(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2) {
    return std::norm(vector_form_factor(particle_data, id, s, m_1, m_2)) * cube(momentum(std::sqrt(s), m_1, m_2)) / std::sqrt(s);
}

std::vector<VectorPair> vector_pairs(Pythia8::ParticleData& particle_data, int id) {
    std::vector<VectorPair> result;
    auto const& entry = *particle_data.particleDataEntryPtr(id);
    for (int pos = 0; pos < entry.sizeChannels(); ++pos) {
        auto const& channel = entry.channel(pos);
        if (channel.multiplicity() != 2 || particle_data.spinType(channel.product(0)) != 1 || particle_data.spinType(channel.product(1)) != 1) continue;
        result.push_back({pos, particle_data.m0(channel.product(0)), particle_data.m0(channel.product(1)), channel.bRatio()});
    }
    return result;
}

Pythia8::Vec4 transverse_current(Pythia8::Vec4 const& p_1, Pythia8::Vec4 const& p_2) {
    auto q = p_1 + p_2;
    return p_1 - p_2 - (p_1.m2Calc() - p_2.m2Calc()) / q.m2Calc() * q;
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

NeutrinoDecays::NeutrinoDecays(Pythia8::ParticleData* particle_data_, Pythia8::Rndm* rndm_, Pythia8::CoupSM* coup_sm_) : particle_data(particle_data_), rndm(rndm_), coup_sm(coup_sm_) {}

bool NeutrinoDecays::handles(NeutrinoChannel channel) const {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : case NeutrinoChannel::lepton_vector :
        case NeutrinoChannel::neutrino_vector : case NeutrinoChannel::leptons : case NeutrinoChannel::neutrino_leptons :
        case NeutrinoChannel::neutrinos : return true;
        default : return false; // quarks are fragmented by Pythia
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
        case NeutrinoChannel::lepton_vector : case NeutrinoChannel::neutrino_vector :
            if (pseudoscalars(products)) // [ubar_l h (1 - gamma_5) u_N] F(s)
                return std::norm(vector_form_factor(*particle_data, products.ids[1], momenta[1].m2Calc(), products.masses[2], products.masses[3]))
                    * lepton_tensor(transverse_current(momenta[2], momenta[3]), momenta[0], k);
            return vector_lepton_tensor(momenta[1], momenta[0], k); // [ubar_l eps (1 - gamma_5) u_N], V undecayed or isotropic
        case NeutrinoChannel::leptons : // l'+ nu_l' l-: [ubar_l gamma^mu P_L u_N][ubar_nu gamma_mu P_L v_l'], as muon decay
            return (k * momenta[0]) * (momenta[1] * momenta[2]);
        case NeutrinoChannel::neutrino_leptons : case NeutrinoChannel::neutrinos : { // nu f fbar: [ubar_nu gamma^mu P_L u_N][ubar_f gamma_mu (C_L P_L + C_R P_R) v_f]
            auto [left, right] = chiral_couplings(channel, products.ids);
            return sqr(left) * (k * momenta[2]) * (momenta[0] * momenta[1]) + sqr(right) * (k * momenta[1]) * (momenta[0] * momenta[2])
                + left * right * sqr(products.masses[1]) * (k * momenta[0]);
        }
        default : warn("NeutrinoDecays: no matrix element for", products.ids);
    }
    return 0.;
}

bool NeutrinoDecays::generate(NeutrinoChannel channel, double m_N, Products& products) {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : return two_body(m_N, products);
        case NeutrinoChannel::lepton_vector : case NeutrinoChannel::neutrino_vector : return vector_meson(m_N, products);
        case NeutrinoChannel::leptons : case NeutrinoChannel::neutrino_leptons : case NeutrinoChannel::neutrinos : return three_body(channel, m_N, products);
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

// The rho and K* get their mass from the vector current, as in the width of NeutrinoResonance: the s density summed over
// the two-pseudoscalar decays of the V. They decay here into the products of their decay table, picked as Pythia does
// (onMode; for K* Pythia's HadronWidths makes the branching ratios depend on the mass, here they are those of the table):
// into two pseudoscalars through the current, the pair at that s with its share of the density, so that only pairs above
// their threshold appear; into the radiative and leptonic products isotropically. If these do not fit (eta gamma below
// m_eta), for V -> 3 or 4 bodies (rho0 -> 3 pi, pi0 pi0 gamma, 4 pi: 1.6e-4) and for a V that may not decay, the V stays
// undecayed with that mass and Pythia decays it later.
bool NeutrinoDecays::vector_meson(double m_N, Products& products) {
    int id = products.ids[1];
    if (!(is_rho(std::abs(id)) || is_K_star(std::abs(id)))) return two_body(m_N, products);
    auto entry = particle_data->particleDataEntryPtr(id);
    auto pairs = vector_pairs(*particle_data, id);
    double m_l = particle_data->mSel(products.ids[0]), s = 0.;
    std::size_t pair = 0;
    if (entry->canDecay() && entry->mayDecay() && entry->preparePick(id)) {
        auto const& channel = entry->pickChannel();
        if (std::any_of(pairs.begin(), pairs.end(), [&](VectorPair const& each) { return &entry->channel(each.channel) == &channel; })) {
            auto open = pairs;
            for (auto& each : open) each.ratio = entry->channel(each.channel).currentBR(); // onMode
            if (vector_mass(id, m_N, m_l, open, s, pair)) {
                add_products(entry->channel(open[pair].channel), id, products);
                vector_current(m_N, s, products);
                return true;
            }
        } else if (channel.multiplicity() == 2 && vector_mass(id, m_N, m_l, pairs, s, pair)) {
            add_products(channel, id, products);
            double m = std::sqrt(s), m_1 = particle_data->mSel(products.ids[2]), m_2 = particle_data->mSel(products.ids[3]);
            if (m > m_1 + m_2) { // isotropic in the V frame
                auto [k_l, q] = rndm->phaseSpace2(m_N, m_l, m);
                auto [p_1, p_2] = rndm->phaseSpace2(m, m_1, m_2);
                p_1.bst(q, m);
                p_2.bst(q, m);
                products.masses = {m_l, m, m_1, m_2};
                products.momenta = {k_l, q, p_1, p_2};
                return true;
            }
            products.ids.resize(2);
            products.mothers.resize(2);
        }
    }
    if (s == 0. && !vector_mass(id, m_N, m_l, pairs, s, pair)) return false;
    auto [k_l, q] = rndm->phaseSpace2(m_N, m_l, std::sqrt(s)); // the V undecayed
    products.masses = {m_l, std::sqrt(s)};
    products.momenta = {k_l, q};
    return true;
}

void NeutrinoDecays::add_products(Pythia8::DecayChannel const& channel, int id, Products& products) const {
    for (int pos = 0; pos < channel.multiplicity(); ++pos) {
        int product = channel.product(pos);
        products.ids.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product);
        products.mothers.push_back(2);
    }
}

bool NeutrinoDecays::pseudoscalars(Products const& products) const {
    return products.ids.size() == 4 && particle_data->spinType(products.ids[2]) == 1 && particle_data->spinType(products.ids[3]) == 1;
}

// |M|^2 = |F(s)|^2 T(h, k_l, k_N) with T = lepton_tensor(), s = q^2, q = p_1 + p_2. Over the directions of P_1 in the V frame
// h^mu h^nu averages to 4/3 p*^2 (q^mu q^nu / s - g^mu nu), so T to 4/3 p*^2 (k_l k_N + 2 (k_l q)(k_N q) / s), and with the
// phase space ds p_l / m_N p* / sqrt(s) the density of s is
//     sum_i w_i |F_i(s)|^2 p_i*^3 / sqrt(s) p_l (k_l k_N + 2 (k_l q)(k_N q) / s)
// over the pairs i of the V with weights w_i (their branching ratios), from the lowest threshold to m_N - m_l, as the pi pi
// spectrum of tau decays that gives g_rho (not cut at mMin and mMax of the V) and as the width of NeutrinoResonance; sampled
// with a Breit-Wigner and rejection. The pair at that s is picked with probability w_i |F_i|^2 p_i*^3 / sum.
bool NeutrinoDecays::vector_mass(int id, double m_N, double m_l, std::vector<VectorPair> const& pairs, double& m2, std::size_t& pair) {
    double m_V = particle_data->m0(id), width = particle_data->mWidth(id), low = sqr(m_N), high = sqr(m_N - m_l);
    for (auto const& each : pairs) if (each.ratio > 0.) low = std::min(low, sqr(each.m_1 + each.m_2));
    if (pairs.empty() || m_N <= m_l || low >= high) return false;
    auto u_low = std::atan((low - sqr(m_V)) / (m_V * width)), u_high = std::atan((high - sqr(m_V)) / (m_V * width));
    auto s_of = [&](double u) { return sqr(m_V) + m_V * width * std::tan(u); };
    std::vector<double> rho(pairs.size());
    auto weight = [&](double s) { // density of s over the Breit-Wigner of the sampling
        double k_l_k_N = (sqr(m_N) + sqr(m_l) - s) / 2., k_l_q = (sqr(m_N) - sqr(m_l) - s) / 2., k_N_q = (sqr(m_N) - sqr(m_l) + s) / 2.;
        double sum = 0.;
        for (std::size_t i = 0; i < pairs.size(); ++i)
            sum += rho[i] = pairs[i].ratio * vector_spectral_function(*particle_data, id, s, pairs[i].m_1, pairs[i].m_2);
        return sum * momentum(m_N, m_l, std::sqrt(s)) * (k_l_k_N + 2. * k_l_q * k_N_q / s) * (sqr(s - sqr(m_V)) + sqr(m_V * width));
    };
    auto key = std::make_tuple(std::abs(id), int(1e6 * pairs.front().ratio), int(1e6 * pairs.back().ratio), int(1e5 * m_l), int(1e5 * m_N));
    if (!max_weight.count(key)) {
        double max = 0.;
        for (int point = 0; point <= 1000; ++point) max = std::max(max, weight(s_of(u_low + (u_high - u_low) * point / 1000.)));
        max_weight[key] = 1.2 * max;
    }
    auto& max = max_weight[key];
    for (int tries = 0; tries < 100000; ++tries) {
        m2 = s_of(u_low + (u_high - u_low) * rndm->flat());
        double now = weight(m2);
        if (now > max) {
            warn("NeutrinoDecays: weight", now, "above maximum", max, "for", id);
            max = 1.2 * now;
        }
        if (now < max * rndm->flat()) continue;
        double pick = rndm->flat() * std::accumulate(rho.begin(), rho.end(), 0.);
        for (pair = 0; pair + 1 < pairs.size() && pick >= rho[pair]; ++pair) pick -= rho[pair];
        return true;
    }
    m2 = 0.;
    return false;
}

// l V P_1 P_2 at m(V)^2 = s: the l V direction isotropic, and in the V frame, where k_l and k_N have the same momentum k,
// T = 4 p*^2 (k_l k_N + 2 k^2 cos^2 theta) with theta the angle of P_1 to the V direction
void NeutrinoDecays::vector_current(double m_N, double s, Products& products) {
    double m_l = particle_data->mSel(products.ids[0]), m_1 = particle_data->mSel(products.ids[2]), m_2 = particle_data->mSel(products.ids[3]);
    double m = std::sqrt(s);
    auto [k_l, q] = rndm->phaseSpace2(m_N, m_l, m);
    double a = (sqr(m_N) + sqr(m_l) - s) / 2., b = 2. * sqr(q.pAbs() * m_N / m); // k_l k_N, 2 k^2
    Pythia8::Vec4 p_1, p_2;
    double cos_theta;
    do { // accepted with probability >= 1/3
        std::tie(p_1, p_2) = rndm->phaseSpace2(m, m_1, m_2);
        cos_theta = (p_1.px() * q.px() + p_1.py() * q.py() + p_1.pz() * q.pz()) / (p_1.pAbs() * q.pAbs());
    } while (a + b * sqr(cos_theta) < (a + b) * rndm->flat());
    p_1.bst(q, m);
    p_2.bst(q, m);
    products.masses = {m_l, m, m_1, m_2};
    products.momenta = {k_l, q, p_1, p_2};
}

// m_23 with the phase-space weight p_1 p_23 and isotropic two-body decays give flat phase space, then the spin-summed |M|^2
bool NeutrinoDecays::three_body(NeutrinoChannel channel, double m_N, Products& products) {
    double m_1 = particle_data->mSel(products.ids[0]), m_2 = particle_data->mSel(products.ids[1]), m_3 = particle_data->mSel(products.ids[2]);
    if (m_N <= m_1 + m_2 + m_3) return false;
    products.masses = {m_1, m_2, m_3};
    double low = m_2 + m_3, high = m_N - m_1;
    double phase_space_max = momentum(m_N, m_1, low) * momentum(high, m_2, m_3);
    double max = maximum(channel, m_N, products);
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    for (int tries = 0; tries < 100000; ++tries) {
        double m_23 = low + (high - low) * rndm->flat();
        if (momentum(m_N, m_1, m_23) * momentum(m_23, m_2, m_3) < phase_space_max * rndm->flat()) continue;
        auto [k_2, k_3] = rndm->phaseSpace2(m_23, m_2, m_3);
        auto [k_1, k_23] = rndm->phaseSpace2(m_N, m_1, m_23);
        k_2.bst(k_23, m_23);
        k_3.bst(k_23, m_23);
        products.momenta = {k_1, k_2, k_3};
        double weight = matrix_element(channel, products, k_N, Pythia8::Vec4());
        if (weight > max) warn("NeutrinoDecays: weight", weight, "above maximum", max, "for", products.ids);
        if (weight >= max * rndm->flat()) return true;
    }
    return false;
}

// (nu_alpha, l_beta, lbar_beta) and (nu_alpha, nu_beta, nubar_beta), or their charge conjugates
std::pair<double, double> NeutrinoDecays::chiral_couplings(NeutrinoChannel channel, std::vector<int> const& ids) const {
    if (channel == NeutrinoChannel::neutrinos) return {std::abs(ids[0]) == std::abs(ids[1]) ? 1. : .5, 0.};
    double sin2 = coup_sm->sin2thetaW();
    return {- .5 + sin2 + (neutrino_of(std::abs(ids[1])) == std::abs(ids[0]) ? 1. : 0.), sin2};
}

// With x = k_N k_a = m_N E_a at rest, (k_N k_a)(k_b k_c) = x (m_N^2 + m_a^2 - m_b^2 - m_c^2 - 2 x) / 2 <= (m_N^2 + m_a^2 - m_b^2 - m_c^2)^2 / 16,
// and k_N k_a <= m_N^2 / 2 for a massless a
double NeutrinoDecays::maximum(NeutrinoChannel channel, double m_N, Products const& products) const {
    auto const& m = products.masses;
    auto bound = [&](int a, int b, int c) { return sqr(sqr(m_N) + sqr(m[a]) - sqr(m[b]) - sqr(m[c])) / 16.; };
    if (channel == NeutrinoChannel::leptons) return bound(0, 1, 2);
    auto [left, right] = chiral_couplings(channel, products.ids);
    return sqr(left) * bound(2, 0, 1) + sqr(right) * bound(1, 0, 2) + std::max(0., left * right) * sqr(m[1] * m_N) / 2.;
}

}
