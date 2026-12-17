#pragma once
#include "ModeHelper.hpp"

#include <mrock/iEoM/XPResolvent.hpp>

namespace Hubbard::Helper {
class XPModes : public ModeHelper, protected mrock::iEoM::XPResolvent<global_floating_type> {
protected:
    using _parent_algorithm = mrock::iEoM::XPResolvent<global_floating_type>;

    static constexpr int hermitian_size = 7;
    static constexpr int antihermitian_size = 5;

    const std::array<int, hermitian_size> hermitian_offsets;
    const std::array<int, antihermitian_size> antihermitian_offsets;

    static constexpr std::array<int, 4> cdw_basis_positions{2, 3, 9, 10};

    void fill_M();
    virtual void fill_matrices() override;
    void create_starting_states();

public:
    XPModes(mrock::utility::InputFileReader& input)
        : ModeHelper(input),
          _parent_algorithm(SQRT_SALT),
          hermitian_offsets{0,
                            Constants::BASIS_SIZE,
                            2 * Constants::BASIS_SIZE,
                            (5 * Constants::BASIS_SIZE) / 2,
                            3 * Constants::BASIS_SIZE,
                            4 * Constants::BASIS_SIZE,
                            5 * Constants::BASIS_SIZE},
          antihermitian_offsets{0, Constants::BASIS_SIZE, 2 * Constants::BASIS_SIZE, (5 * Constants::BASIS_SIZE) / 2,
                                3 * Constants::BASIS_SIZE} {};

    virtual bool matrix_is_negative() override;
    virtual std::vector<ResolventReturnData> compute_collective_modes() override;
};
}  // namespace Hubbard::Helper