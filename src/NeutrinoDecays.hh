#pragma once

#include <complex>
#include <functional>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

#include "Pythia8/Basics.h"
#include "Pythia8/ParticleData.h"
#include "Pythia8/StandardModel.h"

namespace hnl {

// The spin of the HNL between its production and its decay.
//
// Every HNL vertex is V-A: the HNL couples through its mixing with a left-handed neutrino. Between the chiral projectors,
// P_L u ubar P_R = P_L (k - m s) / 2 P_R and P_L v vbar P_R = P_L (k + m s) / 2 P_R for a spinor of momentum k, mass m and
// spin four-vector s (u ubar = (k + m)(1 + gamma_5 s) / 2, v vbar = (k - m)(1 + gamma_5 s) / 2, s the physical spin).
// So |M|^2 of a process with an HNL of spin s is half the spin-summed |M|^2 with
//     k_N -> k_N - L m_N s
// in the trace of the HNL line only (not in q^2 or the form factors), where L = +1 if the HNL is created or annihilated
// like a neutrino (u spinor: B0 -> D- mu+ N, tau- -> N pi-, N -> mu- pi+) and L = -1 like an antineutrino (v spinor:
// Lambda_b -> Lambda_c mu- N, tau- -> nu_tau mu- N, N -> mu+ pi-). L is fixed by lepton-number conservation at the vertex
// (lepton_number() of the other leptons); a Majorana HNL is created and decays with either sign, a Dirac one only with L
// = +1 (N) or -1 (Nbar).
//
// The spin-summed |M|^2 of the production is linear in k_N, J.k_N, which gives the polarisation four-vector of the HNL,
//     P = L (m_N J / (J.k_N) - k_N / m_N),     P.k_N = 0, -P.P <= 1,
// and the decay distribution of the polarised HNL is |M|^2 of the decay at s = P: for a narrow HNL the chain factorises,
// sum_spins |sum_s M_D(s) M_P(s)|^2 = |M_P|^2_summed |M_D(P)|^2. Checked against the chain with explicit spinors,
// including the Majorana propagator of lepton-number violating chains.

// 2 (k_a h)(k_b h) - h^2 (k_a k_b): a quarter of the spin-summed trace of [ubar_a h (1 - gamma_5) v_b] for a real current h
double lepton_tensor(Pythia8::Vec4 const& h, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b);

// the same for a vector meson of momentum p, summed over its three real polarisation vectors
double vector_lepton_tensor(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b);

// J with f(v) = J.v for all v, for f linear in v (the spin-summed |M|^2 as a function of k_N)
Pythia8::Vec4 gradient(std::function<double(Pythia8::Vec4 const&)> const& f);

// polarisation four-vector P = L (m_N J / (J.k_N) - k_N / m_N) of an HNL produced with the J of its |M|^2; zero if J.k_N <= 0
Pythia8::Vec4 polarisation(Pythia8::Vec4 const& J, Pythia8::Vec4 const& k_N, int L);

// Form factor F(s), F(0) = 1, of the vector current of V -> P_1 P_2 (rho -> pi pi, K* -> K pi),
// <P_1 P_2|J^mu|0> ~ F(s) h^mu with h = (p_1 - p_2)_T: p-wave Breit-Wigners with running widths, the V with the mass and
// width of the particle data and its excitations as in Pythia's tau decays (Kuhn-Santamaria: rho(1450), rho(1700);
// K*(1410)). In the narrow-width limit the current is g_V times the polarisation vector of the V.
std::complex<double> vector_form_factor(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2);

// |F(s)|^2 p*^3 / sqrt(s) of V -> P_1 P_2: the spectral function of the pair up to a constant (a narrow V has
// g_V^2 / m_V^2 delta(s - m_V^2))
double vector_spectral_function(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2);

// a decay V -> P_1 P_2 of a rho or K* in its decay table: position, masses and branching ratio
struct VectorPair {
    int channel;
    double m_1, m_2, ratio;
};

std::vector<VectorPair> vector_pairs(Pythia8::ParticleData& particle_data, int id);

// h = (p_1 - p_2) - q (p_1^2 - p_2^2) / q^2, q = p_1 + p_2: the spin-one part of p_1 - p_2
Pythia8::Vec4 transverse_current(Pythia8::Vec4 const& p_1, Pythia8::Vec4 const& p_2);

// The HNL channels of NeutrinoResonance by their matrix element: l P and l V, nu P0 and nu V0 (two-body), l l' nu
// through the charged current (meMode 94), nu l l and nu nu nubar (meMode 0), and quarks (meMode 93, 94)
enum class NeutrinoChannel { lepton_pseudoscalar, lepton_vector, neutrino_pseudoscalar, neutrino_vector, leptons, neutrino_leptons, neutrinos, quarks, unknown };

NeutrinoChannel neutrino_channel(Pythia8::DecayChannel const& channel);

// Decay products as Pythia's DecayHandler::chainDecay() takes them, without the decaying particle: ids, masses, momenta
// and the mother of each, 0 for the decaying particle and k for the k-th product (counted from 1), so that a product can
// decay in turn (e.g. N -> l rho, rho -> pi pi with the correlations of the whole chain)
struct Products {
    std::vector<int> ids;
    std::vector<int> mothers;
    std::vector<double> masses;
    std::vector<Pythia8::Vec4> momenta;
};

// HNL decays with the spin of the HNL. A channel needs two things: generate(), the products of the HNL at rest distributed
// as the spin-summed |M|^2, and matrix_element(), |M|^2 of the decay of an HNL with spin s, linear in s (in any
// normalisation, so that M(s) + M(-s) is the spin sum). decay() then rotates the generated products at random until they
// are accepted with M(s) / (M(s) + M(-s)) <= 1. This is exact because the spin-summed distribution is rotation invariant
// and the spin-dependent part averages to zero over the rotations. Channels for which handles() is false go back to
// Pythia (partons that it fragments).
// l V and nu V: the rho and K* get their mass from the vector current, as the widths of NeutrinoResonance, and decay here
// as well, l (V -> P_1 P_2) with the vector current F(s) h (the V stays in the event record with mass m(P_1 P_2)) or, for
// its radiative and leptonic decays, isotropically in its frame as in Pythia; a V that may not decay stays undecayed with
// that mass. Other vectors are left to Pythia undecayed, with the polarisations of the V summed.
//
// The three-lepton channels are the four-fermion interactions of the HNL below the W and Z masses. N -> nu_alpha f fbar
// (f = l_beta, nu_beta) is the Z exchange and, for f = l_alpha, the W exchange, Fierz rearranged (coefficient +1 for
// (V-A) x (V-A) of anticommuting fields) into the same form,
//     M = -4 G_F / sqrt2 U [ubar_nu gamma^mu P_L u_N][ubar_f gamma_mu (C_L P_L + C_R P_R) v_f],
//     l_beta: C_L = -1/2 + sin^2 theta_W + delta_alpha beta, C_R = sin^2 theta_W,
//     nu_beta: C_L = (1 + delta_alpha beta) / 2, C_R = 0 (for alpha = beta both neutrinos come from either current: the
//     amplitude doubles, the phase space of the identical neutrinos halves),
// so that sum |M|^2 = 128 G_F^2 |U|^2 [C_L^2 (k_N k_fbar)(k_nu k_f) + C_R^2 (k_N k_f)(k_nu k_fbar) + C_L C_R m_f^2 (k_N k_nu)].
// Integrated, this is the width of NeutrinoResonance (1805.08567 eq. (3.4) and table 3 with C_1 = C_L^2 + C_R^2, C_2 = C_L C_R;
// eq. (3.5) for 3 nu).
// N -> l_alpha- l_beta+ nu_beta (alpha != beta) is the W exchange alone, C_L = 1, C_R = 0, as muon decay.
struct NeutrinoDecays {
    NeutrinoDecays(Pythia8::ParticleData* particle_data_, Pythia8::Rndm* rndm_, Pythia8::CoupSM* coup_sm_);
    // whether decay() generates this kind of channel
    bool handles(NeutrinoChannel channel) const;
    // the HNL id (negative: Dirac antineutrino, products conjugated as in Pythia) of mass m_N at rest with polarisation
    // four-vector s (s = (P, 0), |P| <= 1) decays into the products of the channel; their momenta in the HNL rest frame.
    // False if the channel is not handled or the products do not fit.
    bool decay(int id, Pythia8::DecayChannel const& channel, double m_N, Pythia8::Vec4 const& s, Products& products);
    // |M|^2 of N(k_N, spin s) -> products, up to a constant; linear in s. For three leptons |M|^2 / (64 G_F^2 |U|^2), summed
    // over the spins of the products
    double matrix_element(NeutrinoChannel channel, Products const& products, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const;
private:
    // the products (ids set) of the HNL at rest, distributed as the spin-summed |M|^2
    bool generate(NeutrinoChannel channel, double m_N, Products& products);
    // two products, isotropic, masses from the particle data (as Pythia)
    bool two_body(double m_N, Products& products);
    // l V or nu V; the rho and K* get their mass from the vector current and decay here (or stay undecayed), the other
    // vectors in Pythia
    bool vector_meson(double m_N, Products& products);
    // the products of a decay of the V (id) in the products of the HNL
    void add_products(Pythia8::DecayChannel const& channel, int id, Products& products) const;
    // m2 = m(V)^2 of N -> l V from the vector current summed over the pairs with weights ratio, and the pair at that mass
    bool vector_mass(int id, double m_N, double m_l, std::vector<VectorPair> const& pairs, double& m2, std::size_t& pair);
    // l V, V -> P_1 P_2 through the vector current at m(V)^2 = s
    void vector_current(double m_N, double s, Products& products);
    // products l V P_1 P_2 with two pseudoscalars from the V
    bool pseudoscalars(Products const& products) const;
    // three leptons with the spin-summed matrix_element()
    bool three_body(NeutrinoChannel channel, double m_N, Products& products);
    // C_L and C_R of the three leptons (products in the order of the channel)
    std::pair<double, double> chiral_couplings(NeutrinoChannel channel, std::vector<int> const& ids) const;
    // upper bound of matrix_element() of the unpolarised HNL at rest
    double maximum(NeutrinoChannel channel, double m_N, Products const& products) const;
    Pythia8::ParticleData* particle_data;
    Pythia8::Rndm* rndm;
    Pythia8::CoupSM* coup_sm;
    std::map<std::tuple<int, int, int, int, int>, double> max_weight;
};

}
