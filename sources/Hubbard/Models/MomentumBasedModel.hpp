#pragma once
#include "../NumericalMomentum.hpp"
#include "BaseModel.hpp"

#include <mrock/symbolic_operators/Coefficient.hpp>

#include <cstddef>

namespace Hubbard::Models {
template <typename DataType, std::size_t Dimension>
class MomentumBasedModel : public BaseModel<DataType> {
protected:
    void init() override {
        this->hamilton = SpinorMatrix::Zero(this->SPINOR_SIZE, this->SPINOR_SIZE);
        this->rho = SpinorMatrix::Zero(this->SPINOR_SIZE, this->SPINOR_SIZE);

        this->computeChemicalPotential();
        this->parameterCoefficients = {
            0.5 * this->U_OVER_N - 4. * this->V_OVER_N,   // CDW
            0.5 * this->U_OVER_N,                         // AFM
            this->U_OVER_N,                               // SC
            this->V_OVER_N,                               // Gamma SC
            this->V_OVER_N,                               // Xi SC
            this->U_OVER_N,                               // Eta
            this->V_OVER_N,                               // Occupation Up
            this->V_OVER_N,                               // Occupation Down
            (0.5 * this->U_OVER_N + 4. * this->V_OVER_N)  // Phase seperation
        };
    };
    using ParameterVector = typename BaseModel<DataType>::ParameterVector;
    virtual void fillHamiltonian(const NumericalMomentum<Dimension>& k_values) = 0;
    virtual void addToParameterSet(ComplexParameterVector& F, const NumericalMomentum<Dimension>& k_values) = 0;

    void computeChemicalPotential() override { this->chemical_potential = 0.5 * this->U + (2 * Dimension) * this->V; };

public:
    static constexpr SystemType SYSTEM_TYPE = static_cast<SystemType>(Dimension);

    virtual void iteration_step(const ParameterVector& x, ParameterVector& F) override {
        F.fill(DataType{});
        std::conditional_t<mrock::utility::is_complex_v<DataType>, ComplexParameterVector&, ComplexParameterVector>
            complex_F = F;

        std::copy(x.begin(), x.end(), this->model_attributes.begin());

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            this->fillRho();
            this->addToParameterSet(complex_F, ks);
        } while (ks.iterateHalfBZ());

        if constexpr (!mrock::utility::is_complex_v<DataType>) {
            complexParametersToReal(complex_F, F);
        }
        this->applyIteration(F);

        F -= x;
    };

    MomentumBasedModel(const ModelParameters& _params) : BaseModel<DataType>(_params) { computeChemicalPotential(); };
    MomentumBasedModel(const ModelParameters& _params,
                       const std::size_t _spinor_size,
                       const std::size_t number_of_attributes)
        : BaseModel<DataType>(_params, _spinor_size, number_of_attributes) {
        computeChemicalPotential();
    };

    template <typename StartingValuesDataType>
    MomentumBasedModel(const ModelParameters& _params, const ModelAttributes<StartingValuesDataType>& startingValues)
        : BaseModel<DataType>(_params, startingValues) {
        computeChemicalPotential();
    };

    inline global_floating_type compute_coefficient(const mrock::symbolic_operators::Coefficient& coeff,
                                                    const Eigen::Vector<int, Dimension>& momentum) const {
        if (coeff.name == "\\epsilon_0") {
            NumericalMomentum<Dimension> temp{index_vector_to_k_vector(momentum)};
            return temp.unperturbed_energy() - this->chemical_potential;
        }
        if (coeff.name == "\\frac{U}{N}") {
            return this->U_OVER_N;
        }
        if (coeff.name == "\\tilde{V}") {
            NumericalMomentum<Dimension> temp{index_vector_to_k_vector(momentum)};
            return this->V_OVER_N * temp.gamma();
        }
        throw(std::invalid_argument("Could not find the coefficient: " + coeff.name));
    };

    // saves all one particle energies to reciever
    virtual void getAllEnergies(std::vector<global_floating_type>& reciever) override {
        reciever.reserve(this->SPINOR_SIZE * Constants::BASIS_SIZE / 2);
        Eigen::SelfAdjointEigenSolver<SpinorMatrix> solver;

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            solver.compute(this->hamilton, false);
            for (std::size_t i = 0U; i < this->SPINOR_SIZE; i++) {
                reciever.push_back(solver.eigenvalues()(i));
            }
        } while (ks.iterateHalfBZ());
    };

    inline virtual global_floating_type entropyPerSite() override {
        using std::log;
        global_floating_type entropy{};

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            this->hamilton_solver.compute(this->hamilton, false);

            entropy += std::accumulate(this->hamilton_solver.eigenvalues().begin(),
                                       this->hamilton_solver.eigenvalues().end(), global_floating_type{},
                                       [this](global_floating_type current, global_floating_type toAdd) {
                                           auto occ = BaseModel<DataType>::fermi_dirac(toAdd);
                                           // Let's just not take the ln of 0. Negative numbers cannot be reached
                                           // (because math...)
                                           return (occ > DEFAULT_PRECISION ? current - occ * log(occ) : current);
                                       });
        } while (ks.iterateHalfBZ());
        return entropy / Constants::BASIS_SIZE;
    };

    inline virtual global_floating_type internalEnergyPerSite() override {
        global_floating_type energy{};

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            this->hamilton_solver.compute(this->hamilton, false);

            energy += std::accumulate(this->hamilton_solver.eigenvalues().begin(),
                                      this->hamilton_solver.eigenvalues().end(), global_floating_type{},
                                      [this](global_floating_type current, global_floating_type toAdd) {
                                          return current + toAdd * BaseModel<DataType>::fermi_dirac(toAdd);
                                      });
        } while (ks.iterateHalfBZ());
        return energy / Constants::BASIS_SIZE;
    };

    global_floating_type higgs_sum_rule() {
        global_floating_type occ_sum{};
        global_floating_type occ_squared{};
        global_floating_type f{};
        global_floating_type f_squared{};

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            this->fillRho();
            occ_sum += this->get_n_down();
            occ_squared += this->get_n_down() * this->get_n_down();
            f += std::real(this->get_f());
            f_squared += std::real(this->get_f()) * std::real(this->get_f());
        } while (ks.iterateFullBZ());
        occ_sum /= Constants::BASIS_SIZE;
        occ_squared /= Constants::BASIS_SIZE;
        f_squared /= Constants::BASIS_SIZE;
        f *= 4 * f;
        f /= Constants::BASIS_SIZE;

        std::cout << f << "   " << occ_sum << "   " << occ_squared << "   " << f_squared << std::endl;

        return 1 - 2 * (occ_sum - occ_squared + f_squared);
    };

    global_floating_type cdw_in_sc_sum_rule() {
        global_floating_type occ{};
        global_floating_type f{};

        NumericalMomentum<Dimension> ks;
        do {
            this->fillHamiltonian(ks);
            this->fillRho();
            occ += this->get_n_down() * this->get_n_down_Q();
            f += std::real(this->get_f()) * std::real(this->get_f());
        } while (ks.iterateFullBZ());
        occ /= Constants::BASIS_SIZE;
        f /= Constants::BASIS_SIZE;

        std::cout << f << "   " << occ << std::endl;
        return 1 + 2 * (f - occ);
    };
};
}  // namespace Hubbard::Models