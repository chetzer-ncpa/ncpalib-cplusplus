/**
 * @file NCPA/propagation/FieldPropagationModel.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 10, 2026
 * @version 1.0.0
 * @brief Abstract base class for propagation models that produce a structured
 *        `FieldGrid<DIMS, output_type>` (e.g. transmission loss or complex
 *        acoustic pressure).
 *
 * `NCPA::propagation::FieldPropagationModel<DIMS, output_type>` serves as the
 * shared intermediate base for gridded-field propagation paradigms such as
 * parabolic equations, normal modes, and wavenumber integration. It implements
 * full-field retrieval (`field()`, `tloss()`), unit-aware axis slicing
 * (`tloss(constant_axes)`), and decibel conversion (`tloss_db()`) once via
 * the Non-Virtual Interface pattern so concrete subclasses only need to
 * populate `_field_grid` inside `_run()` (or override `_field()` /
 * `tloss(constant_axes)` for streaming/on-the-fly models).
 *
 * @code{.cpp}
 * #include "NCPA/propagation/FieldPropagationModel.hpp"
 *
 * class Simple2DModel
 *     : public NCPA::Cloneable<
 *           Simple2DModel,
 *           NCPA::propagation::FieldPropagationModel<2>> {
 *   public:
 *     Simple2DModel() = default;
 *   protected:
 *     void _setup() override { ... }
 *     void _run() override {
 *         _field_grid.axis_labels = { "r", "z" };
 *         // populate _field_grid.axes and _field_grid.values
 *     }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/propagation/FieldGrid.hpp"
#include "NCPA/propagation/PropagationModel.hpp"
#include "NCPA/propagation/declarations.hpp"

#include <complex>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Intermediate abstract base class for structured-grid
         *        propagation models (`DIMS` = 1, 2, or 3).
         *
         * Inherits directly from `PropagationModel` (not `Cloneable`, as this
         * class remains abstract). Concrete subclasses should inherit from
         * `NCPA::Cloneable<Derived, FieldPropagationModel<DIMS, output_type>>`
         * (or a further specialized intermediate base such as
         * `ParabolicEquationModel<DIMS, output_type>`).
         *
         * @tparam DIMS Number of spatial dimensions of the computed field
         *         (`1`, `2`, or `3`).
         * @tparam output_type Field element type (defaults to
         *         `std::complex<double>`).
         */
        template<size_t DIMS, typename output_type>
        class FieldPropagationModel : public PropagationModel {
                static_assert(
                    DIMS >= 1 && DIMS <= 3,
                    "FieldPropagationModel dimensionality must be 1, 2, or 3" );

            public:
                /// @brief Element type of the computed propagation field.
                using value_type                 = output_type;
                /// @brief Full `DIMS`-dimensional `FieldGrid` type.
                using field_type                 = FieldGrid<DIMS, output_type>;
                /// @brief Variant return type for arbitrary axis slices.
                using slice_result_type          = FieldSliceResult<output_type>;
                /// @brief Compile-time spatial dimensionality.
                static constexpr size_t rank     = DIMS;

                /// @brief Virtual destructor.
                virtual ~FieldPropagationModel() = default;

                /**
                 * @brief Returns the spatial dimensionality `DIMS`.
                 * @return `DIMS`.
                 */
                size_t dimensions() const override { return DIMS; }

                /**
                 * @brief Returns a const reference to the full computed
                 *        `FieldGrid`.
                 * @return Const reference to the `DIMS`-D field grid.
                 * @throws std::logic_error If `run()` has not been called yet.
                 */
                virtual const field_type& field() const {
                    this->_require_results();
                    return this->_field();
                }

                /**
                 * @brief Returns the full `DIMS`-D transmission-loss / complex
                 *        pressure field.
                 * @return Copy of the full `FieldGrid<DIMS, output_type>`.
                 * @throws std::logic_error If `run()` has not been called yet.
                 */
                virtual field_type tloss() const { return this->field(); }

                /**
                 * @brief Returns a reduced-dimension slice of the computed
                 *        field by fixing zero or more named axes.
                 *
                 * Defaults to slicing `field()` at the nearest grid point
                 * along each requested axis (with automatic unit conversion).
                 * Subclasses that stream slices without retaining the full
                 * `DIMS`-D grid may override this method directly.
                 *
                 * @param constant_axes List of `(axis, value)` pairs to fix.
                 * @return `FieldSliceResult<output_type>` holding the reduced
                 *         `FieldGrid` or 0-D scalar (`WithUnits<output_type>`).
                 * @throws std::logic_error If `run()` has not been called yet.
                 * @throws std::invalid_argument If duplicate axes are given or
                 *         the field grid is invalid.
                 * @throws std::out_of_range If any axis label is unknown.
                 */
                virtual slice_result_type tloss(
                    const std::vector<AxisValue>& constant_axes ) const {
                    return this->field().slice( constant_axes );
                }

                /**
                 * @brief Returns the full field converted to decibels
                 *        (`20 * log10(|v| / reference)`).
                 *
                 * Enabled when `output_type` is `std::complex<double>`.
                 *
                 * @tparam T SFINAE helper matching `output_type`.
                 * @param reference Positive reference amplitude (defaults to
                 *        `1.0`).
                 * @param floor_db Minimum dB floor for zero-magnitude samples
                 *        (defaults to `-300.0`).
                 * @return Real-valued `FieldGrid<DIMS, double>` in decibels.
                 * @throws std::logic_error If `run()` has not been called yet.
                 * @throws std::invalid_argument If `reference <= 0.0`.
                 */
                template<typename T = output_type,
                         std::enable_if_t<
                             std::is_same_v<T, std::complex<double>>, int>
                         = 0>
                FieldGrid<DIMS, double> tloss_db(
                    double reference = 1.0, double floor_db = -300.0 ) const {
                    return to_db( this->field(), reference, floor_db );
                }

            protected:
                /**
                 * @brief Returns a const reference to the underlying field
                 *        storage (defaults to `_field_grid`).
                 * @return Const reference to the stored `field_type`.
                 */
                virtual const field_type& _field() const { return _field_grid; }

                /**
                 * @brief Clears `_field_grid` when `reset()` is invoked.
                 */
                void _reset() override { _field_grid = field_type {}; }

                /// @brief Default storage populated by concrete subclasses in `_run()`.
                field_type _field_grid;
        };

    }  // namespace propagation
}  // namespace NCPA
