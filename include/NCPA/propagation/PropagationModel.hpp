/**
 * @file NCPA/propagation/PropagationModel.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @version 1.1.0
 * @brief Abstract `Configurable` and `CloneBase` root class for acoustic
 *        propagation models.
 *
 * Defines `NCPA::propagation::PropagationModel`, providing a uniform
 * parameter-management interface (`NCPA::config::Configurable`), polymorphic
 * cloning (`NCPA::CloneBase`), shared `NCPA::atmos::Atmosphere` attachment,
 * and a validated `setup()` / `run()` / `reset()` execution lifecycle shared
 * across parabolic equation, normal mode, wavenumber integration, ray-tracing,
 * and waveform propagation models.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/PropagationModel.hpp"
 *
 * class MyModel
 *     : public NCPA::Cloneable<MyModel, NCPA::propagation::PropagationModel> {
 *   public:
 *     MyModel() {
 *         add_parameter( NCPA::config::Parameter( "frequency", 0.5 )
 *                            .set_description( "Source frequency (Hz)" ) );
 *     }
 *     size_t dimensions() const override { return 2; }
 *   protected:
 *     void _setup() override { _require_atmosphere(); }
 *     void _run() override {
 *         // compute propagation
 *     }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/configuration.hpp"
#include "NCPA/propagation/declarations.hpp"

#include <chrono>
#include <cstddef>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <utility>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Abstract polymorphic root class for all acoustic propagation
         *        models.
         *
         * Combines `NCPA::config::Configurable<PropagationModel>` for typed,
         * validated parameters, `NCPA::CloneBase<PropagationModel>` for
         * polymorphic cloning, an optional shared `NCPA::atmos::Atmosphere`,
         * and a Non-Virtual Interface (`setup()`, `run()`, `reset()`) managing
         * lifecycle readiness flags.
         *
         * Concrete leaf subclasses should inherit from
         * `NCPA::Cloneable<Derived, ImmediateParent>` and implement
         * `dimensions()`, `_setup()`, and `_run()`.
         */
        class PropagationModel
            : public NCPA::config::Configurable<PropagationModel>,
              public NCPA::CloneBase<PropagationModel> {
            public:
                /// @brief Virtual destructor.
                virtual ~PropagationModel() = default;

                /**
                 * @brief Returns the spatial dimensionality of this
                 *        propagation model (e.g. `1`, `2`, or `3`).
                 * @return Model dimensionality.
                 */
                virtual size_t dimensions() const = 0;

                /**
                 * @brief Attaches a shared `NCPA::atmos::Atmosphere` to this
                 *        model and invalidates any cached setup or results.
                 * @param atm Shared pointer to an `Atmosphere` (may be
                 *        `nullptr` to clear).
                 * @return Reference to `*this` for method chaining.
                 */
                PropagationModel& set_atmosphere(
                    std::shared_ptr<const NCPA::atmos::Atmosphere> atm ) {
                    _atmosphere = std::move( atm );
                    _invalidate();
                    return *this;
                }

                /**
                 * @brief Attaches a copy of @p atm to this model and
                 *        invalidates any cached setup or results.
                 * @param atm Atmosphere object to copy into shared ownership.
                 * @return Reference to `*this` for method chaining.
                 */
                PropagationModel& set_atmosphere(
                    const NCPA::atmos::Atmosphere& atm ) {
                    return set_atmosphere(
                        std::make_shared<const NCPA::atmos::Atmosphere>(
                            atm ) );
                }

                /**
                 * @brief Indicates whether an `Atmosphere` is currently
                 *        attached.
                 * @return `true` if an atmosphere has been set, `false`
                 *         otherwise.
                 */
                bool has_atmosphere() const noexcept {
                    return static_cast<bool>( _atmosphere );
                }

                /**
                 * @brief Returns a const reference to the attached
                 *        `Atmosphere`.
                 * @return Const reference to the model's `Atmosphere`.
                 * @throws std::logic_error If no atmosphere has been set.
                 */
                const NCPA::atmos::Atmosphere& atmosphere() const {
                    _require_atmosphere();
                    return *_atmosphere;
                }

                /**
                 * @brief Returns the shared pointer to the attached
                 *        `Atmosphere` (or `nullptr` if unset).
                 * @return Shared pointer to the `Atmosphere`.
                 */
                std::shared_ptr<const NCPA::atmos::Atmosphere> atmosphere_ptr()
                    const noexcept {
                    return _atmosphere;
                }

                /**
                 * @brief Validates parameters and prepares internal solver
                 *        state by invoking `_setup()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If parameter validation fails.
                 */
                virtual PropagationModel& setup() {
                    auto result = this->config().validate();
                    if (!result) {
                        throw std::invalid_argument(
                            "PropagationModel::setup(): invalid "
                            "configuration: "
                            + result.summary( "; " ) );
                    }
                    _is_setup    = false;
                    _has_results = false;
                    _setup();
                    _is_setup = true;
                    return *this;
                }

                /**
                 * @brief Executes the propagation model by invoking `_run()`.
                 *
                 * Automatically calls `setup()` first if `is_setup()` is
                 * `false`.
                 *
                 * @return Reference to `*this` for method chaining.
                 */
                virtual PropagationModel& run() {
                    if (!_is_setup) {
                        setup();
                    }
                    _has_results = false;
                    _start_timer();
                    _run();
                    _stop_timer();
                    _has_results = true;
                    return *this;
                }

                /**
                 * @brief Clears cached setup and computed results by invoking
                 *        `_reset()`.
                 * @return Reference to `*this` for method chaining.
                 */
                virtual PropagationModel& reset() {
                    _reset();
                    _invalidate();
                    return *this;
                }

                /**
                 * @brief Returns the elapsed execution time of the current or
                 *        most recent `run()` in seconds.
                 * @return Elapsed wall-clock time in seconds.
                 */
                virtual double time() {
                    _check_timer();
                    return _elapsed.count();
                }

                /**
                 * @brief Reports whether the timer is running or not.
                 * @return `true` if running, `false` otherwise.
                 */
                bool is_running() const noexcept { return _is_running; }

                /**
                 * @brief Reports whether `setup()` has completed since the
                 *        last reset or atmosphere change.
                 * @return `true` if set up, `false` otherwise.
                 */
                bool is_setup() const noexcept { return _is_setup; }

                /**
                 * @brief Reports whether `run()` has completed and results are
                 *        available.
                 * @return `true` if results are populated, `false` otherwise.
                 */
                bool has_results() const noexcept { return _has_results; }

                /**
                 * @brief Writes all configured parameters and their formatted
                 *        values to @p os.
                 * @param os Destination output stream (defaults to
                 *        `std::cout`).
                 */
                virtual void print_parameters( std::ostream& os
                                               = std::cout ) const {
                    os << "Parameters:\n";
                    for (const auto& parampair : this->config()) {
                        os << "  " << parampair.first << ": "
                           << parampair.second.format_value() << "\n";
                    }
                }

            protected:
                /// @brief Subclass hook performing grid/solver initialization.
                virtual void _setup() = 0;

                /// @brief Subclass hook executing the propagation calculation.
                virtual void _run() = 0;

                /// @brief Optional subclass hook releasing cached
                /// state/results.
                virtual void _reset() {}

                /// @brief Marks cached setup and results as stale.
                void _invalidate() noexcept {
                    _is_setup    = false;
                    _has_results = false;
                }

                /**
                 * @brief Explicitly updates the results-ready flag.
                 *
                 * Useful for stepping models whose callers drive `step()`
                 * manually outside `run()` and inspect intermediate or final
                 * results once populated.
                 *
                 * @param ready Whether results are currently valid and
                 *        readable (defaults to `true`).
                 */
                void _mark_results_ready( bool ready = true ) noexcept {
                    _has_results = ready;
                }

                /**
                 * @brief Throws `std::logic_error` if no atmosphere is set.
                 * @throws std::logic_error When `has_atmosphere()` is `false`.
                 */
                void _require_atmosphere() const {
                    if (!_atmosphere) {
                        throw std::logic_error(
                            "PropagationModel: atmosphere has not been set" );
                    }
                }

                /**
                 * @brief Throws `std::logic_error` if `setup()` has not run.
                 * @throws std::logic_error When `is_setup()` is `false`.
                 */
                void _require_setup() const {
                    if (!_is_setup) {
                        throw std::logic_error(
                            "PropagationModel: setup() must be called first" );
                    }
                }

                /**
                 * @brief Throws `std::logic_error` if `run()` has not produced
                 *        results yet.
                 * @throws std::logic_error When `has_results()` is `false`.
                 */
                void _require_results() const {
                    if (!_has_results) {
                        throw std::logic_error(
                            "PropagationModel: no results available (call "
                            "run() first)" );
                    }
                }

                /**
                 * @brief Updates `_elapsed` with the current wall-clock
                 *        duration if the run timer is active.
                 */
                void _check_timer() {
                    if (_is_running) {
                        // if we're still running, update the clock first
                        _elapsed = std::chrono::high_resolution_clock::now()
                                 - _timer;
                    }
                }

                /**
                 * @brief Starts the internal run timer and marks the model as
                 *        running.
                 */
                void _start_timer() {
                    _is_running = true;
                    _timer = std::chrono::high_resolution_clock::now();
                }

                /**
                 * @brief Stops the internal run timer and records the total
                 *        elapsed duration.
                 */
                void _stop_timer() {
                    _is_running = false;
                    _elapsed = std::chrono::high_resolution_clock::now()
                                 - _timer;
                }

            private:
                std::shared_ptr<const NCPA::atmos::Atmosphere> _atmosphere;
                bool _is_setup    = false;
                bool _has_results = false;
                bool _is_running  = false;

                std::chrono::_V2::system_clock::time_point _timer;
                std::chrono::duration<double> _elapsed;
        };

    }  // namespace propagation
}  // namespace NCPA
