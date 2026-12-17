#pragma once
#include "DOSBasedModel.hpp"

#include <mrock/utility/Selfconsistency/BroydenSolver.hpp>

namespace Hubbard::Models::DOSModels {
template <class DOS>
class BroydenDOS : public DOSBasedModel<global_floating_type, DOS> {
private:
    const std::size_t _MaxPreBroydenIterations;

public:
    explicit BroydenDOS(const ModelParameters& _params, std::size_t MaxPreBroydenIterations = 300U)
        : DOSBasedModel<global_floating_type, DOS>(_params), _MaxPreBroydenIterations(MaxPreBroydenIterations){};
    BroydenDOS(const ModelParameters& _params,
               const ModelAttributes<global_floating_type>& startingValues,
               std::size_t MaxPreBroydenIterations = 300U)
        : DOSBasedModel<global_floating_type, DOS>(_params, startingValues),
          _MaxPreBroydenIterations(MaxPreBroydenIterations){};

    virtual ModelAttributes<global_floating_type> computePhases() override {
        auto solver = mrock::utility::Selfconsistency::make_broyden<global_floating_type>(this, &this->model_attributes,
                                                                                          _MaxPreBroydenIterations);
        return solver.compute(true);
    };
};
}  // namespace Hubbard::Models::DOSModels