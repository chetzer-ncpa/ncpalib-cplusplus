#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/types.hpp"

#include <vector>

namespace NCPA {
    namespace interpolation {

        namespace details {
            template<typename FloatType>
            FloatType extrapolate_coordinate(
                extrapolator_type extype, FloatType x,
                const std::pair<FloatType, FloatType>& lims ) {
                FloatType df;
                switch (extype) {
                    case extrapolator_type::FORBIDDEN:
                        if (x < lims.first || x > lims.second) {
                            throw ExtrapolationForbidden();
                        }
                        return x;
                    case extrapolator_type::CONSTANT:
                        return std::clamp( x, lims.first, lims.second );
                    case extrapolator_type::PERIODIC:
                        df = lims.second - lims.first;
                        while (x < lims.first) {
                            x += df;
                        }
                        while (x > lims.second) {
                            x -= df;
                        }
                        return x;
                    default:
                        throw UnsupportedExtrapolator();
                }
                return x;
            }
        }  // namespace details

        template<typename FloatType>
        class abstract_spline : public CloneBase<abstract_spline<FloatType>> {
            public:
                using value_type  = FloatType;
                using parent_type = CloneBase<abstract_spline<FloatType>>;

                abstract_spline()          = default;
                virtual ~abstract_spline() = default;

                virtual FloatType eval_f( const std::vector<FloatType>& x )
                    = 0;
                virtual FloatType eval_df( const std::vector<FloatType>& x,
                                           size_t wrt )                = 0;
                virtual FloatType eval_ddf( const std::vector<FloatType>& x,
                                            size_t wrt1, size_t wrt2 ) = 0;
                virtual FloatType eval_dddf( const std::vector<FloatType>& x,
                                             size_t wrt1, size_t wrt2,
                                             size_t wrt3 )             = 0;
                virtual interpolator_type_t interptype() const         = 0;
                virtual void ready()                                   = 0;
                virtual void set_f_value( std::vector<size_t> offsets,
                                          FloatType val )              = 0;

                // these are implemented downstream
                virtual void clear()                          = 0;
                virtual size_t dimensions() const             = 0;
                virtual void init( std::vector<size_t> dims ) = 0;
                virtual std::vector<std::pair<FloatType, FloatType>> limits()
                    const                                    = 0;
                virtual void set_axis_value( size_t axnum, size_t index,
                                             FloatType val ) = 0;
                virtual size_t size() const                  = 0;

                // template<typename... Coords>
                // std::vector<FloatType> check_coordinates( Coords... coords )
                // {
                //     std::vector<FloatType> c { static_cast<FloatType>(
                //         coords )... };
                //     if (c.size() != this->dimensions()) {
                //         throw InvalidDimensions( "Number of coordinates does
                //         "
                //                                  "not match dimensions" );
                //     }
                // }

                virtual std::vector<FloatType> adjust_coordinates(
                    std::vector<FloatType> c ) {
                    _check_extrapolators();
                    // std::vector<FloatType> c { static_cast<FloatType>(
                    //     coords )... };
                    if (c.size() != this->dimensions()) {
                        throw InvalidDimensions( "Number of coordinates does "
                                                 "not match dimensions" );
                    }
                    auto dimpairs = this->limits();
                    for (size_t i = 0; i < this->dimensions(); ++i) {
                        c.at( i ) = details::extrapolate_coordinate(
                            _extrapolators.at( i ), c.at( i ),
                            this->limits().at( i ) );
                    }
                    return c;
                }

                virtual std::vector<extrapolator_type>
                    default_extrapolators() {
                    return std::vector<extrapolator_type>(
                        this->dimensions(), extrapolator_type::CONSTANT );
                }

                template<typename... Coords>
                FloatType eval_f( Coords... coords ) {
                    return this->eval_f(
                        this->adjust_coordinates( std::vector<FloatType> {
                            static_cast<FloatType>( coords )... } ) );
                }

                template<typename... Coords,
                         typename = typename std::enable_if<
                             NCPA::types::all_arithmetic_v<Coords...>>::type>
                FloatType eval_df( Coords... coords ) {
                    std::vector<FloatType> c { static_cast<FloatType>(
                        coords )... };
                    if (c.size() == this->dimensions() + 1) {
                        size_t wrt = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        return this->eval_df( this->adjust_coordinates( c ),
                                              wrt );
                    } else if (c.size() == this->dimensions()
                               && this->dimensions() == 1) {
                        return this->eval_df( this->adjust_coordinates( c ),
                                              0 );
                    } else {
                        throw _ambiguous_coordinates( c, 1, "first" );
                    }
                }

                template<typename... Coords,
                         typename = typename std::enable_if<
                             NCPA::types::all_arithmetic_v<Coords...>>::type>
                FloatType eval_ddf( Coords... coords ) {
                    std::vector<FloatType> c { static_cast<FloatType>(
                        coords )... };
                    if (c.size() == this->dimensions() + 2) {
                        size_t wrt2 = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        size_t wrt1 = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        return this->eval_ddf( this->adjust_coordinates( c ),
                                               wrt1, wrt2 );
                    } else if (c.size() == this->dimensions()
                               && this->dimensions() == 1) {
                        return this->eval_ddf( this->adjust_coordinates( c ),
                                               0, 0 );
                    } else {
                        throw _ambiguous_coordinates( c, 2, "second" );
                    }
                }

                template<typename... Coords,
                         typename = typename std::enable_if<
                             NCPA::types::all_arithmetic_v<Coords...>>::type>
                FloatType eval_dddf( Coords... coords ) {
                    std::vector<FloatType> c { static_cast<FloatType>(
                        coords )... };
                    if (c.size() == this->dimensions() + 3) {
                        size_t wrt3 = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        size_t wrt2 = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        size_t wrt1 = static_cast<size_t>( c.back() + 0.1 );
                        c.pop_back();
                        return this->eval_dddf( this->adjust_coordinates( c ),
                                                wrt1, wrt2, wrt3 );
                    } else if (c.size() == this->dimensions()
                               && this->dimensions() == 1) {
                        return this->eval_dddf( this->adjust_coordinates( c ),
                                                0, 0, 0 );
                    } else {
                        throw _ambiguous_coordinates( c, 3, "third" );
                    }
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x, const Container2& f ) {
                    this->_check_dimensions( 1 );
                    if (x.size() != f.size()) {
                        throw InputSizesDoNotMatch(
                            "x and f vectors different sizes" );
                    }
                    this->init( x.size() );
                    for (size_t i = 0; i < x.size(); ++i) {
                        this->set_axis_value( 0, i, x.at( i ) );
                        this->set_f_value( i, f.at( i ) );
                    }
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& f ) {
                    this->_check_dimensions( 2 );
                    if (( x1.size() * x2.size() ) != f.size()) {
                        throw InputSizesDoNotMatch(
                            "x and f vectors different sizes" );
                    }
                    this->init( x1.size(), x2.size() );
                    for (size_t i = 0; i < x1.size(); ++i) {
                        this->set_axis_value( 0, i, x1.at( i ) );
                        for (size_t j = 0; j < x2.size(); ++j) {
                            if (i == 0) {
                                this->set_axis_value( 1, j, x2.at( j ) );
                            }
                            this->set_f_value(
                                std::vector<size_t> { i, j },
                                f.at( std::vector<size_t> { i, j } ) );
                        }
                    }
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& f ) {
                    if (( x1.size() * x2.size() * x3.size() ) != f.size()) {
                        throw InputSizesDoNotMatch(
                            "x and f vectors different sizes" );
                    }
                    this->init( x1.size(), x2.size(), x3.size() );
                    for (size_t i = 0; i < x1.size(); ++i) {
                        this->set_axis_value( 0, i, x1.at( i ) );
                        for (size_t j = 0; j < x2.size(); ++j) {
                            if (i == 0) {
                                this->set_axis_value( 1, j, x2.at( j ) );
                            }
                            for (size_t k = 0; k < x3.size(); ++k) {
                                if (i == 0 && j == 0) {
                                    this->set_axis_value( 2, k, x3.at( k ) );
                                }
                                this->set_f_value(
                                    std::vector<size_t> { i, j, k },
                                    f.at( std::vector<size_t> { i, j, k } ) );
                            }
                        }
                    }
                }

                template<typename... Dims>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                void set_extrapolator( extrapolator_type extype ) {
                    for (size_t i = 0; i < this->dimensions(); ++i) {
                        this->set_extrapolator( i, extype );
                    }
                }

                void set_extrapolator( size_t axis,
                                       extrapolator_type extype ) {
                    _check_dimensions(axis);
                    if (_extrapolators.size() < this->dimensions()) {
                        _extrapolators.resize( this->dimensions() );
                    }
                    _extrapolators[ axis ] = extype;
                }

                virtual void set_f_value( size_t offset, FloatType val ) {
                    this->set_f_value( std::vector<size_t> { offset }, val );
                }

                virtual void set_f_value( size_t o1, size_t o2,
                                          FloatType val ) {
                    this->set_f_value( std::vector<size_t> { o1, o2 }, val );
                }

                virtual void set_f_value( size_t o1, size_t o2, size_t o3,
                                          FloatType val ) {
                    this->set_f_value( std::vector<size_t> { o1, o2, o3 },
                                       val );
                }

                friend void swap( abstract_spline<FloatType>& a,
                                  abstract_spline<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( a._extrapolators, b._extrapolators );
                }

            protected:
                std::vector<extrapolator_type> _extrapolators;

                AmbiguousCoordinates _ambiguous_coordinates(
                    std::vector<FloatType> c, size_t derivnum,
                    std::string derivname ) const {
                    std::ostringstream oss;
                    oss << "Expected ";
                    if (this->dimensions() == 1) {
                        oss << this->dimensions() << " or ";
                    }
                    oss << this->dimensions() + derivnum << " arguments for "
                        << derivname << " derivative: ("
                        << _num_list( "x", this->dimensions() ) << ","
                        << _num_list( "wrt", 1 ) << ")";

                    if (this->dimensions() == 1) {
                        oss << " or (" << _num_list( "x", this->dimensions() )
                            << ") assuming wrt1 == 0";
                    }
                    oss << ".";
                    return AmbiguousCoordinates( oss.str() );
                }

                template<typename T>
                void _check_dimensions( const std::vector<T>& x ) const {
                    if (x.size() != this->dimensions()) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( this->dimensions() )
                            + " coordinates, got "
                            + std::to_string( x.size() ) );
                    }
                }

                void _check_dimensions( size_t n ) const {
                    if (n > this->dimensions()) {
                        throw DimensionsDoNotMatch(
                            "Dimension " + std::to_string( n )
                            + " invalid, only have "
                            + std::to_string( this->dimensions() )
                            + " dimensions." );
                    }
                }

                template<typename T>
                void _check_dimensions(
                    const NCPA::arrays::SmartVector<T>& x ) const {
                    if (x.rank() != this->dimensions()) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( this->dimensions() )
                            + " dimensions, got "
                            + std::to_string( x.rank() ) );
                    }
                }

                void _check_extrapolators() {
                    if (_extrapolators.empty()) {
                        _extrapolators = this->default_extrapolators();
                    }
                }

                void _check_wrt( size_t n ) const {
                    if (n >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Cannot differentiate by invalid dimension "
                            + std::to_string( n ) );
                    }
                }

                std::string _num_list( std::string base, size_t n ) const {
                    std::ostringstream oss;
                    for (size_t i = 0; i < n; ++i) {
                        if (i > 0) {
                            oss << ",";
                        }
                        oss << base << i + 1;
                    }
                    return oss.str();
                }
        };

        template<typename FloatType, typename AxesType, typename FType>
        class typed_spline : public abstract_spline<FloatType> {
            public:
                typed_spline()          = default;
                virtual ~typed_spline() = default;
                typed_spline(
                    const typed_spline<FloatType, AxesType, FType>& other )
                    = default;

                AxesType& axes( size_t n ) {
                    if (n >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Dimensions " + std::to_string( n )
                            + " too large for "
                            + std::to_string( this->dimensions() )
                            + "-D interpolator" );
                    }
                    this->init_axes();
                    return _axes.at( n );
                }

                const AxesType& axes( size_t n ) const {
                    if (n >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Dimensions " + std::to_string( n )
                            + " too large for "
                            + std::to_string( this->dimensions() )
                            + "-D interpolator" );
                    }
                    if (_axes.empty()) {
                        throw InterpolatorNotReady(
                            "Axes have not been defined!" );
                    }
                    return _axes.at( n );
                }

                virtual void clear() override {
                    for (auto& ax : _axes) {
                        ax.clear();
                    }
                    _f_vals.clear();
                }

                FType& f() { return _f_vals; }

                const FType& f() const { return _f_vals; }

                virtual void init_axes() {
                    if (_axes.size() < this->dimensions()) {
                        _axes.resize( this->dimensions() );
                    }
                }

                void set_axis_value( size_t axnum, size_t index,
                                     FloatType val ) override {
                    _axes.at( axnum ).at( index ) = val;
                }

                std::vector<std::pair<FloatType, FloatType>> limits()
                    const override {
                    std::vector<std::pair<FloatType, FloatType>> lim;
                    for (auto ax : _axes) {
                        lim.push_back(
                            std::make_pair( ax.front(), ax.back() ) );
                    }
                    return lim;
                }

                size_t size() const override {
                    size_t n = 1;
                    for (const auto& ax : _axes) {
                        n *= ax.size();
                    }
                    return n;
                }


            protected:
                std::vector<AxesType> _axes;
                FType _f_vals;
        };

        template<typename FloatType>
        class spline1d : public typed_spline<FloatType, std::vector<FloatType>,
                                             std::vector<FloatType>> {
            public:
                using parent_t
                    = typed_spline<FloatType, std::vector<FloatType>,
                                   std::vector<FloatType>>;
                using AxesType = std::vector<FloatType>;
                using FType    = std::vector<FloatType>;

                using parent_t::init;
                spline1d()          = default;
                virtual ~spline1d() = default;

                size_t dimensions() const override { return 1; }

                void init( std::vector<size_t> dims ) override {
                    this->_check_dimensions( dims );
                    this->axes( 0 ).resize( dims.front() );

                    this->f().resize( dims.front() );
                }

                void set_f_value( std::vector<size_t> offsets,
                                  FloatType val ) override {
                    this->_check_dimensions( offsets );
                    this->f().at( offsets.front() ) = val;
                }
        };

        template<typename FloatType>
        class spline2d
            : public typed_spline<FloatType, std::vector<FloatType>,
                                  NCPA::arrays::SmartArray<2, FloatType>> {
            public:
                using parent_t
                    = typed_spline<FloatType, std::vector<FloatType>,
                                   NCPA::arrays::SmartArray<2, FloatType>>;
                using AxesType = std::vector<FloatType>;
                using FType    = NCPA::arrays::SmartArray<2, FloatType>;

                using parent_t::init;
                spline2d()          = default;
                virtual ~spline2d() = default;

                size_t dimensions() const override { return 2; }

                void init( std::vector<size_t> dims ) override {
                    this->_check_dimensions( dims );
                    for (size_t i = 0; i < this->dimensions(); ++i) {
                        this->axes( i ).resize( dims.at( i ) );
                    }
                    this->f().resize( dims );
                }

                void set_f_value( std::vector<size_t> offsets,
                                  FloatType val ) override {
                    this->_check_dimensions( offsets );
                    this->f().at( offsets.at( 0 ), offsets.at( 1 ) ) = val;
                }
        };

        template<typename FloatType>
        class spline3d
            : public typed_spline<FloatType, std::vector<FloatType>,
                                  NCPA::arrays::SmartArray<3, FloatType>> {
            public:
                using parent_t
                    = typed_spline<FloatType, std::vector<FloatType>,
                                   NCPA::arrays::SmartArray<3, FloatType>>;
                using AxesType = std::vector<FloatType>;
                using FType    = NCPA::arrays::SmartArray<3, FloatType>;
                using parent_t::init;

                spline3d()          = default;
                virtual ~spline3d() = default;

                size_t dimensions() const override { return 3; }

                void init( std::vector<size_t> dims ) override {
                    this->_check_dimensions( dims );
                    for (size_t i = 0; i < this->dimensions(); ++i) {
                        this->axes( i ).resize( dims.at( i ) );
                    }
                    this->f().resize( dims );
                }

                void set_f_value( std::vector<size_t> offsets,
                                  FloatType val ) override {
                    this->_check_dimensions( offsets );
                    this->f().at( offsets.at( 0 ), offsets.at( 1 ),
                                  offsets.at( 2 ) ) = val;
                }
        };
    }  // namespace interpolation
}  // namespace NCPA
