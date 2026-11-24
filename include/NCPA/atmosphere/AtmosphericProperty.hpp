#pragma once
/*





*/


#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/exceptions.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/math.hpp"
#include "NCPA/units.hpp"

#include <array>
#include <map>
#include <memory>
#include <vector>

namespace NCPA {
    namespace atmos {
        using NCPA::arrays::SmartVector;
        using NCPA::math::axis_t;
        using NCPA::units::ScalarWithUnits;
        using NCPA::units::SmartVectorWithUnits;
        using NCPA::units::VectorWithUnits;
        using NCPA::units::WithUnits;
        using namespace NCPA::interpolation;

        class AtmosphericProperty : public CloneBase<AtmosphericProperty> {
            public:
                AtmosphericProperty() = default;

                AtmosphericProperty( std::string_view tag ) : _tag { tag } {}

                AtmosphericProperty( std::string_view tag ) :
                    _tag { tag } {
                }

                virtual ~AtmosphericProperty() = default;
                AtmosphericProperty( const AtmosphericProperty& other )
                    = default;
                AtmosphericProperty( AtmosphericProperty&& other ) noexcept
                    = default;

                virtual void clear()                                    = 0;
                virtual size_t dimensions() const                       = 0;
                virtual double get( const std::vector<double>& coords ) = 0;
                virtual double get_df( const std::vector<double>& coords,
                                       size_t wrt )                     = 0;
                virtual double get_ddf( const std::vector<double>& coords,
                                        size_t wrt1, size_t wrt2 )      = 0;
                virtual bool ready() const = 0;
                virtual void set(
                    const std::vector<VectorWithUnits<double>>& axes,
                    const SmartVectorWithUnits<double>& f ) = 0;
                virtual void set_dimensions( const std::vector<int>& dims )
                    = 0;

                virtual double get_first_derivative(
                    const std::vector<double>& coords, size_t wrt ) {
                    return this->get_df( coords, wrt );
                }

                virtual double get_second_derivative(
                    const std::vector<double>& coords, size_t wrt1,
                    size_t wrt2 ) {
                    return this->get_ddf( coords, wrt1, wrt2 );
                }

                void set_tag( std::string_view tag ) { _tag = tag; }

                std::string tag() const { return _tag; }

            protected:
                std::string _tag;
        };

        class InterpolatedAtmosphericProperty
            : public Cloneable<InterpolatedAtmosphericProperty,
                               AtmosphericProperty> {
            public:
                using parent_type = Cloneable<InterpolatedAtmosphericProperty,
                               AtmosphericProperty>; 
                InterpolatedAtmosphericProperty() = default;

                InterpolatedAtmosphericProperty(
                    std::string tag, const VectorWithUnits<double>& axis_vals,
                    const VectorWithUnits<double>& property_vals ) :
                    parent_type(tag)
                    {
                    _axes[ 0 ] = axis_vals;
                    _values.get()
                        .resize( property_vals.size() )
                        .copy( property_vals );
                        _values.set_units( property_vals.get_units() );
                }

                InterpolatedAtmosphericProperty(
                    std::string tag, const std::vector<double>& axis_vals,
                    const NCPA::units::Unit& axis_units,
                    const std::vector<double>& property_vals,
                    const NCPA::units::Unit& property_units ) :
                    parent_type(tag) {
                    _axes.resize( 1 );
                    _axes[ 0 ].set( axis_vals, axis_units );
                    _values.get()
                        .resize( property_vals.size() )
                        .copy( property_vals );
                    _values.set_units( property_units );
                }

                template<typename PropertyValueType>
                InterpolatedAtmosphericProperty(
                    std::string tag,
                    const std::vector<VectorWithUnits<double>>& axes_vecs,
                    const WithUnits<PropertyValueType>& values ) :
                    parent_type(tag) {
                        SmartVectorWithUnits vals;
                        vals.get().copy( values.get() );
                        vals.set_units( values.get_units() );
                        this->set( axes_vecs, vals );
                }

                virtual ~InterpolatedAtmosphericProperty() = default;
                InterpolatedAtmosphericProperty(
                    const InterpolatedAtmosphericProperty& other ) = default;

                void clear() override {
                    _dimensions          = 0;
                    _internal_dimensions = 0;
                    _axes.clear();
                    _values.get().clear();
                    _dimension_map.clear();
                    _spline.reset();
                }

                size_t dimensions() const override { return _dimensions; }

                double get( const std::vector<double>& coords ) override {
                    _check_spline();
                    return _spline->eval_f( _coords_to_internal( coords ) );
                }

                virtual double get_df( const std::vector<double>& coords,
                                       size_t wrt ) override {
                    _check_spline();
                    size_t iwrt = _dimension_map.at( wrt );
                    if (iwrt < 0) {
                        return 0.0;
                    } else {
                        return _spline->eval_df( _coords_to_internal( coords ),
                                                 iwrt );
                    }
                }

                virtual double get_ddf( const std::vector<double>& coords,
                                        size_t wrt1, size_t wrt2 ) override {
                    _check_spline();
                    size_t iwrt1 = _dimension_map.at( wrt1 );
                    size_t iwrt2 = _dimension_map.at( wrt2 );
                    if (iwrt1 < 0 || iwrt2 < 0) {
                        return 0.0;
                    } else {
                        return _spline->eval_ddf(
                            _coords_to_internal( coords ), iwrt1, iwrt2 );
                    }
                }

                bool ready() const override {
                    return !(_axes.empty() || _values.get().empty());
                }
                
                void set( const std::vector<VectorWithUnits<double>>& axes,
                          const SmartVectorWithUnits<double>& f ) override {
                    this->clear();
                    std::vector<int> dims;
                    std::vector<size_t> internal_dims;
                    for (auto& ax : axes) {
                        dims.emplace_back( static_cast<int>( ax.size() ) );
                        if (dims.back() > 1) {
                            _axes.emplace_back( ax );
                            internal_dims.emplace_back( dims.back() );
                        }
                    }
                    this->set_dimensions( dims );

                    switch (_internal_dimensions) {
                        case 1:
                            _inttype = NCPA_ATMOSPHERE_DEFAULT_1D_INTERPOLATOR;
                            break;
                        case 2:
                            _inttype = NCPA_ATMOSPHERE_DEFAULT_2D_INTERPOLATOR;
                        default:
                            throw std::out_of_range(
                                "Internal 3-D grids not supported" );
                    }
                    _values = f.get().squeeze();
                    _values.set_units( f.get_units() );
                    if (_values.get().rank() != _axes.size()) {
                        throw std::out_of_range(
                            "Mismatch between data dimensions and number of "
                            "non-singleton axes" );
                    }
                    _spline = NCPA::interpolation::InterpolatorFactory::build<
                        double>( _inttype );
                    _spline->init( internal_dims );
                    switch (_axes.size()) {
                        case 1:
                            _spline->fill( _axes.at( 0 ), _values.get() );
                            break;
                        case 2:
                            _spline->fill( _axes.at( 0 ), _axes.at( 1 ),
                                           _values.get() );
                            break;
                        default:
                            throw std::out_of_range(
                                "Internal 3-D grids not supported" );
                    }
                    _spline->ready();
                }

                void set_dimensions( const std::vector<int>& dims ) override {
                    _dimensions          = 0;
                    _internal_dimensions = 0;
                    _dimension_map.clear();
                    for (auto dim : dims) {
                        if (dim > 1) {
                            _dimension_map[ _dimensions++ ]
                                = _internal_dimensions++;
                        } else {
                            _dimension_map[ _dimensions++ ] = -1;
                        }
                    }
                }


                friend void swap( InterpolatedAtmosphericProperty& a,
                                  InterpolatedAtmosphericProperty& b ) {
                    using std::swap;
                    swap( static_cast<parent_type&>(a), static_cast<parent_type&>(b) );
                    swap( a._dimensions, b._dimensions );
                    swap( a._internal_dimensions, b._internal_dimensions );
                    swap( a._dimension_map, b._dimension_map );
                    swap( a._axes, b._axes );
                    swap( a._values, b._values );
                    swap( a._inttype, b._inttype );
                    swap( a._spline, b._spline );
                }

            protected:
                size_t _dimensions;
                size_t _internal_dimensions;
                std::map<int, int> _dimension_map;
                std::vector<VectorWithUnits<double>> _axes;
                SmartVectorWithUnits<double> _values;
                interpolator_type_t _inttype;
                spline_ptr_t<double> _spline;

                void _check_spline() const {
                    if (!_spline) {
                        throw std::logic_error( "Spline not set up!" );
                    }
                }

                std::vector<double> _coords_to_internal(
                    const std::vector<double> coords ) {
                    std::vector<double> intcoords;
                    for (auto coordpair : _dimension_map) {
                        if (coordpair.second != -1) {
                            intcoords.push_back( coordpair.second );
                        }
                    }
                    return intcoords;
                }
        };

        typedef std::unique_ptr<AtmosphericProperty>
            atmospheric_property_ptr_t;


        // namespace details {
        //     class _atmospheric_property
        //         : public CloneBase<_atmospheric_property> {
        //         public:
        //             _atmospheric_property() = default;

        //             _atmospheric_property( const std::string& key ) :
        //                 _key { key } {}

        //             _atmospheric_property( const std::string& key,
        //                                    std::vector<axis_t> axes ) :
        //                 _key { key }, _axes { std::move( axes ) } {}

        //             _atmospheric_property( const std::string& key,
        //                                    std::vector<std::string> axes ) :
        //                 _key { key } {
        //                 for (auto ax : axes) {
        //                     _axes.push_back( NCPA::math::axis( ax ) );
        //                 }
        //             }

        //             _atmospheric_property(
        //                 const std::string& key,
        //                 std::initializer_list<axis_t> axes ) :
        //                 _key { key }, _axes { axes } {}

        //             _atmospheric_property(
        //                 const std::string& key,
        //                 std::initializer_list<std::string> axes ) :
        //                 _key { key } {
        //                 std::transform( axes.begin(), axes.end(),
        //                                 _axes.begin(), []( std::string c ) {
        //                                     return NCPA::math::axis( c );
        //                                 } );
        //             }

        //             virtual ~_atmospheric_property() = default;

        //             virtual double _get()                      = 0;
        //             virtual double _get( std::vector<double> ) = 0;
        //             virtual double _get_first_derivative( axis_t ax1,
        //                                                   std::vector<double>
        //                                                   )
        //                 = 0;
        //             virtual double _get_second_derivative(
        //                 axis_t ax1, axis_t ax2, std::vector<double> ) = 0;

        //             std::vector<axis_t>& axes() { return _axes; }

        //             const std::vector<axis_t>& axes() const { return _axes;
        //             }

        //             size_t dimensions() const { return _axes.size(); }

        //             template<typename... Coords>
        //             double get( Coords... coords ) {
        //                 std::vector<double> idx { static_cast<double>(
        //                     indices )... };
        //                 if (idx.empty()) {
        //                     return _get();
        //                 } else if (idx.size() == this->dimensions()) {
        //                     return _get( idx );
        //                 } else {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //             }

        //             template<typename... Coords>
        //             double getd( Coords... coords ) {
        //                 std::vector<double> idx { static_cast<double>(
        //                     indices )... };
        //                 if (idx.size() == this->dimensions()) {
        //                     return _get_first_derivative( _axes.front(), idx
        //                     );
        //                 } else {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //             }

        //             template<typename... Coords>
        //             double getd( axis_t ax1, Coords... coords ) {
        //                 std::vector<double> idx { static_cast<double>(
        //                     indices )... };
        //                 if (idx.size() == this->dimensions()) {
        //                     return _get_first_derivative( ax1, idx );
        //                 } else {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //             }

        //             template<typename... Coords>
        //             double getdd( Coords... coords ) {
        //                 std::vector<double> idx { static_cast<double>(
        //                     indices )... };
        //                 if (idx.size() == this->dimensions()) {
        //                     return _get_second_derivative(
        //                         _axes.front(), _axes.front(), idx );
        //                 } else {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //             }

        //             template<typename... Coords>
        //             double getdd( axis_t ax1, axis_t ax2, Coords... coords )
        //             {
        //                 std::vector<double> idx { static_cast<double>(
        //                     indices )... };
        //                 if (idx.size() == this->dimensions()) {
        //                     return _get_second_derivative( ax1, ax2, idx );
        //                 } else {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //             }

        //             NCPA::arrays::SmartVector<double>& values() {
        //                 return _values;
        //             }

        //             const NCPA::arrays::SmartVector<double>& values() const
        //             {
        //                 return _values;
        //             }

        //         protected:
        //             std::string _key;
        //             std::vector<axis_t> _axes;
        //             NCPA::arrays::SmartVector<double> _values;

        //             size_t _ax2dim( axis_t ax ) {
        //                 for (size_t dim = 0; dim < this->dimensions();
        //                 ++dim) {
        //                     if (_axes.at( dim ) == ax) {
        //                         return dim;
        //                     }
        //                 }
        //                 throw InvalidAxis();
        //             }

        //             size_t _ax2dim( std::string ax ) {
        //                 return _ax2dim( NCPA::math::axis( ax ) );
        //             }
        //     };

        //     class _1d_atmospheric_property
        //         : public Cloneable<_atmospheric_property,
        //                            _1d_atmospheric_property> {
        //             typedef Cloneable<_atmospheric_property,
        //                               _1d_atmospheric_property>
        //                 parent_t;

        //         public:
        //             _1d_atmospheric_property()          = default;
        //             virtual ~_1d_atmospheric_property() = default;

        //             template<typename AxesType>
        //             _1d_atmospheric_property(
        //                 const std::string& key, AxesType axes,
        //                 interpolator_1d_type_t interptype
        //                 = NCPA_ATMOSPHERE_DEFAULT_1D_INTERPOLATOR ) :
        //                 parent_t( key, axes ) {
        //                 if (axes.size() != 1) {
        //                     throw WrongNumberOfDimensions();
        //                 }
        //                 _interp = InterpolatorFactory<double,
        //                 double>::build(
        //                     interptype );
        //             }

        //             virtual double _get() override {
        //                 throw WrongNumberOfDimensions(
        //                     "Not a scalar property" );
        //             }

        //             virtual double _get( std::vector<double> ) = 0;
        //             virtual double _get_first_derivative( axis_t ax1,
        //                                                   std::vector<double>
        //                                                   )
        //                 = 0;
        //             virtual double _get_second_derivative(
        //                 axis_t ax1, axis_t ax2, std::vector<double> ) = 0;

        //         protected:
        //             Interpolator1D<double, double> _interp;
        //     };
        // }  // namespace details


    }  // namespace atmos
}  // namespace NCPA
