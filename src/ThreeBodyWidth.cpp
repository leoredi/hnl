#include <algorithm>
#include <cmath>

#include <boost/math/quadrature/tanh_sinh.hpp>

#include "Pythia8/ParticleData.h"

#include "ThreeBodyWidth.hh"
#include "FormFactors.hh"
#include "id.hh"
#include "util/io.hh"
#include "util/math.hh"

namespace hnl {

namespace {

// tanh-sinh quadrature, which copes with the square-root behaviour of the phase space at both limits, to a relative
// precision of 1e-9; warns and returns false if the error estimate stays above 1e-6
template<typename Function>
bool integrate(Function const& function, double from, double to, double& result) {
    result = 0.;
    if (from >= to) return true;
    double error = 0., l1 = 0.;
    static boost::math::quadrature::tanh_sinh<double> const quadrature;
    result = quadrature.integrate(function, from, to, 1e-9, &error, &l1);
    if (error <= 1e-6 * l1) return true;
    warn("three-body integration reached only", error / l1);
    return false;
}

// sqrt(lambda(1, mr_to, x) lambda(x, mr_1, mr_2)), mr: masses squared over m_from^2, x = q^2 / m_from^2
double Lambda(double x, double mr_to, double mr_1, double mr_2) {
    return std::sqrt(std::max(0., kallen(1., mr_to, x) * kallen(x, mr_1, mr_2)));
}

}

void MesonThreeBodyWidth::set_pointers(Pythia8::ParticleData* particle_data_) {
    particle_data = particle_data_;
}

double MesonThreeBodyWidth::get_width(int from_id_, int neutrino_id, int to_id_, int lepton_id_) {

    id_from = std::abs(from_id_);
    id_to = std::abs(to_id_);
    auto id_lepton = std::abs(lepton_id_);
    auto id_neutrino = std::abs(neutrino_id);

    if (!is_meson(id_from)) warn("id from", id_from);
    if (!is_meson(id_to)) warn("id to", id_to);
    if (!is_lepton(id_lepton)) warn("id lepton", id_lepton);
    if (!is_heavy_neutral_lepton(id_neutrino)) warn("id neutrino", id_neutrino);

    if (id_to > id_from && id_from != pdg::K_L && id_to != pdg::pi_plus) warn("decaying", id_from, "to", id_to);

    mHat = particle_data->m0(id_from);
    m_to = particle_data->m0(id_to);

    auto y_h = m_to / mHat;
    auto y_l = particle_data->m0(id_lepton) / mHat;
    auto y_N = particle_data->m0(id_neutrino) / mHat;

    mr_h = sqr(y_h);
    mr_l = sqr(y_l);
    mr_N = sqr(y_N);

    double width;
    if (integrate([this](double xi) { return integrand(xi); }, sqr(y_l + y_N), sqr(1. - y_h), width)) return width;
    warn("MesonThreeBodyWidth: integration failed for", id_from, "->", id_to, id_lepton, id_neutrino);
    return 0.;
}

std::array<double, 4> MesonThreeBodyWidth::form_factors(int from_id_, int to_id_, double q2) {
    id_from = std::abs(from_id_);
    id_to = std::abs(to_id_);
    mHat = particle_data->m0(id_from);
    m_to = particle_data->m0(id_to);
    if (is_vector_meson(id_to)) return vector_form_factors(q2);
    return {form_factor_plus(q2), form_factor_0(q2), 0., 0.};
}

double MesonThreeBodyWidth::form_factor_plus(double q2) const {
    return pseudoscalar_form_factors(id_from, id_to, q2, mHat, m_to)[0];
}

double MesonThreeBodyWidth::form_factor_0(double q2) const {
    return pseudoscalar_form_factors(id_from, id_to, q2, mHat, m_to)[1];
}

// {g, f, a_+, a_-} of eqs. 23 and 24 of 1805.08567 from V, A_0, A_1, A_2
std::array<double, 4> MesonThreeBodyWidth::vector_form_factors(double q2) const {
    auto ff = hnl::vector_form_factors(id_from, id_to, q2, mHat, m_to);
    auto V = ff[0], A0 = ff[1], A1 = ff[2], A2 = ff[3];
    return {V / (mHat + m_to), A1 * (mHat + m_to), - A2 / (mHat + m_to), (A2 * (mHat - m_to) - A1 * (mHat + m_to) + 2 * A0 * m_to) / q2};
}

double MesonThreeBodyWidth::Lambda(double xi) const {
    return hnl::Lambda(xi, mr_h, mr_N, mr_l);
}

double MesonThreeBodyWidth::Gm(double xi) const {
    return xi * (mr_N + mr_l) - sqr(mr_N - mr_l);
}

double MesonThreeBodyWidth::Gp(double xi) const {
    return xi * (mr_N + mr_l) + sqr(mr_N - mr_l);
}

double MesonThreeBodyWidth::F(double xi) const {
    return sqr(1 - xi) - 2 * mr_h * (1 + xi) + sqr(mr_h);
}

double MesonThreeBodyWidth::integrand(double xi) const {
    double mHat2 = sqr(mHat);
    double q2 = xi * mHat2;
    double Lambdaxi = Lambda(xi);
    double Gmxi = Gm(xi);
    double xi2 = sqr(xi);
    double xi3 = xi2 * xi;
    if (!is_vector_meson(id_to)) {
        double ffp2q2 = sqr(form_factor_plus(q2));
        double term1 = ffp2q2 * cube(Lambdaxi) / 3. / xi3;
        double term2 = ffp2q2 * Lambdaxi * Gmxi * kallen(1., mr_h, xi) / 2. / xi3;
        double term3 = sqr(form_factor_0(q2)) * Lambdaxi * Gmxi * sqr(1. - mr_h) / 2. / xi3;
        return term1 + term2 + term3;
    } else {
        auto ffs = vector_form_factors(q2);
        double gq2 = ffs[0];
        double fq2 = ffs[1];
        double Fxi = F(xi);
        double Gpxi = Gp(xi);
        double apq2 = ffs[2];
        double amq2 = ffs[3];
        double term1 = mHat2 * mr_h / 3. / xi2 * sqr(gq2) * Lambdaxi * Fxi * (2 * xi2 - Gpxi);
        double term2 = 1. / 24. / mHat2 / xi3 * sqr(fq2) * Lambdaxi * (3. * Fxi * (xi2 - sqr(mr_l - mr_N)) - sqr(Lambdaxi) + 12. * mr_h * xi * (2 * xi2 - Gpxi));
        double term3 = mHat2 / 24. / xi3 * sqr(apq2) * Lambdaxi * Fxi * (Fxi * (2 * xi2 - Gpxi) + 3. * Gmxi * sqr(1. - mr_h));
        double term4 = mHat2 / 8. / xi * sqr(amq2) * Lambdaxi * Fxi * Gmxi;
        double term5 = 1. / 12. / xi3 * fq2 * apq2 * Lambdaxi * (3 * xi * Fxi * Gmxi + (1 - xi - mr_h) * (3 * Fxi * (xi2 - sqr(mr_l - mr_N)) - sqr(Lambdaxi)));
        double term6 = 1. / 4. / xi2 * fq2 * amq2 * Lambdaxi * Fxi * Gmxi;
        double term7 = mHat2 / 4. / xi2 * apq2 * amq2 * Lambdaxi * Fxi * Gmxi * (1. - mr_h);
        return term1 + term2 + term3 + term4 + term5 + term6 + term7;
    }
}

void NeutrinoThreeBodyWidth::set_pointers(Pythia8::ParticleData* particle_data_, Pythia8::Settings* settings_) {
    particle_data = particle_data_;
    settings = settings_;
}

double NeutrinoThreeBodyWidth::get_mass(int id) const {
    using namespace pdg;
    switch (id) {
    case down : return settings->parm("ParticleData:mdRun");
    case up : return settings->parm("ParticleData:muRun");
    case strange : return settings->parm("ParticleData:msRun");
    case charm : return settings->parm("ParticleData:mcRun");
    case bottom : return settings->parm("ParticleData:mbRun");
    case top : return settings->parm("ParticleData:mtRun");
    default : return particle_data->m0(id);
    }
}

double NeutrinoThreeBodyWidth::get_width(int id_from, int id_lepton, int id_up, int id_down) {

    if (!is_heavy_neutral_lepton(id_from)) warn("id neutrino", id_from);
    if (!is_lepton(id_lepton)) warn("id lepton", id_lepton);
    if (!is_quark(id_down) && !is_lepton(id_down)) warn("id down", id_down);
    if (!is_quark(id_up) && !is_lepton(id_up)) warn("id up", id_up);

    auto m_from = get_mass(id_from);

    auto y_l = get_mass(id_lepton) / m_from;
    auto y_u = get_mass(id_up) / m_from;
    auto y_d = get_mass(id_down) / m_from;

    mr1 = sqr(y_l);
    mr2 = sqr(y_d);
    mr3 = sqr(y_u);

    double width;
    return integrate([this](double x) { return integrand(x); }, sqr(y_d + y_u), sqr(1. - y_l), width) ? width : 0.;
}

double NeutrinoThreeBodyWidth::integrand(double x) const {
    return 12. / x * (x - mr2 - mr3) * (1 + mr1 - x) * Lambda(x, mr1, mr2, mr3);
}

}
