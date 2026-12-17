#include "Constants.hpp"

///////////////////////
// utility functions //
///////////////////////

namespace Hubbard {
// Computes the respective x or y component from a given input index
inline int x(int idx) {
    return idx / (2 * Constants::DISCRETIZATION) - Constants::DISCRETIZATION;
};
inline int y(int idx) {
    return idx % (2 * Constants::DISCRETIZATION) - Constants::DISCRETIZATION;
};
inline global_floating_type gammaFromIndex(int index) {
    return cos(Constants::PI_DIV_DISCRETIZATION * x(index)) + cos(Constants::PI_DIV_DISCRETIZATION * y(index));
};
inline int equal_up_to_Q(const Eigen::Vector2i& l, const Eigen::Vector2i& r) {
    if (l == r)
        return 0;
    if (l(0) == r(0) + Constants::DISCRETIZATION || l(0) == r(0) - Constants::DISCRETIZATION) {
        if (l(1) == r(1) + Constants::DISCRETIZATION || l(1) == r(1) - Constants::DISCRETIZATION) {
            return 1;
        }
    }
    return -1;
};
// returns a value in [0, N_K), note that N_K = 2*constants::k_disc
inline void clean_factor_2pi(Eigen::Vector2i& toClean) {
    // + Q is required for the modulo operation later
    // as well as referencing, which works on indices from 0 to [2pi] and not from [-pi] to [pi]
    for (int i = 0; i < 2; i++) {
        toClean(i) += Constants::DISCRETIZATION;
        if (toClean(i) < 0) {
            toClean(i) = ((2 * Constants::DISCRETIZATION) - abs(toClean(i) % (2 * Constants::DISCRETIZATION))) %
                         (2 * Constants::DISCRETIZATION);
        } else {
            toClean(i) = (toClean(i) % (2 * Constants::DISCRETIZATION)) % (2 * Constants::DISCRETIZATION);
        }
    }
};
inline int addQTo(int k) {
    Eigen::Vector2i l_buf_vec = {x(k), y(k)};
    l_buf_vec(0) += Constants::DISCRETIZATION;
    l_buf_vec(1) += Constants::DISCRETIZATION;
    clean_factor_2pi(l_buf_vec);
    return l_buf_vec(0) * 2 * Constants::DISCRETIZATION + l_buf_vec(1);
};
inline int add_index_momenta(int in, int add, int factor) {
    Eigen::Vector2i in_vec = {x(in), y(in)};
    const Eigen::Vector2i add_vec = {x(add), y(add)};
    in_vec += factor * add_vec;
    clean_factor_2pi(in_vec);
    return in_vec(0) * 2 * Constants::DISCRETIZATION + in_vec(1);
}
inline int add_index_momenta(int in, const Eigen::Vector2i& add, int factor) {
    Eigen::Vector2i in_vec = {x(in), y(in)};
    in_vec += factor * add;
    clean_factor_2pi(in_vec);
    return in_vec(0) * 2 * Constants::DISCRETIZATION + in_vec(1);
}
}  // namespace Hubbard