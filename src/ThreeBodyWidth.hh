#pragma once

#include <array>

namespace Pythia8{
    class ParticleData;
    class Settings;
}

namespace hnl
{

// meson -> meson l N of 1805.08567: the integral over xi = q^2 / m_from^2 of its differential width without the prefactor
// (G_F^2, |V|^2, |U|^2, powers of m_from; see MesonResonance::hnl_width)
struct MesonThreeBodyWidth {
    void set_pointers(Pythia8::ParticleData* particleDataPtrIn);
    double get_width(int from_id_, int neutrino_id, int to_id_, int lepton_id_);
    // {f_+, f_0} for pseudoscalar daughters, {g, f, a_+, a_-} for vector ones (eqs. 22-24 of 1805.08567)
    std::array<double, 4> form_factors(int from_id_, int to_id_, double q2);
private:
    double integrand(double xi) const;
    double Lambda(double xi) const;
    double F(double xi) const;
    double Gp(double xi) const;
    double Gm(double xi) const;
    double form_factor_plus(double q2) const;
    double form_factor_0(double q2) const;
    std::array<double, 4> vector_form_factors(double q2) const;
private:
    Pythia8::ParticleData* particle_data;
    int id_from;
    int id_to;
    double mHat;
    double m_to;
    double mr_h;
    double mr_l;
    double mr_N;
};

// Gamma(N -> l U Dbar) / (G_F^2 m_N^5 |U|^2 / (192 pi^3)), without N_c |V|^2 and the QCD factor of quarks: the
// muon-decay integral with the masses of l, U and D
struct NeutrinoThreeBodyWidth {
    void set_pointers(Pythia8::ParticleData* particle_data_, Pythia8::Settings* settings_);
    double get_width(int from_id_, int neutrino_id, int to_id_, int lepton_id_);
private:
    double integrand(double x) const;
    double get_mass(int id) const;
private:
    Pythia8::ParticleData* particle_data;
    Pythia8::Settings* settings;
    double mr1;
    double mr2;
    double mr3;
};

}
