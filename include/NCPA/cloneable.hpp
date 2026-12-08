/**
 * @file NCPA/cloneable.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief CRTP base classes and type traits for polymorphic cloning.
 *
 * Implements a generic CRTP-based cloning framework for polymorphic class
 * hierarchies. Abstract base classes inherit from @ref NCPA::CloneBase,
 * concrete base classes inherit from @ref NCPA::ConcreteCloneBase, and
 * concrete derived classes inherit from @ref NCPA::Cloneable specifying the
 * derived type and its immediate parent class. Derived classes automatically
 * gain @c clone() (copy-constructed) and @c default_clone()
 * (default-constructed) returning @c std::unique_ptr to the root base class.
 *
 * @code{.cpp}
 * #include "NCPA/cloneable.hpp"
 * #include <memory>
 * #include <string>
 *
 * class Shape : public NCPA::CloneBase<Shape> {
 *     public:
 *         virtual std::string name() const = 0;
 * };
 *
 * class Circle : public NCPA::Cloneable<Circle, Shape> {
 *     public:
 *         Circle() = default;
 *         explicit Circle( double r ) : _radius( r ) {}
 *         std::string name() const override { return "circle"; }
 *     private:
 *         double _radius = 1.0;
 * };
 *
 * Circle c( 3.5 );
 * std::unique_ptr<Shape> copy = c.clone();
 * std::unique_ptr<Shape> fresh = c.default_clone();
 * @endcode
 */
#pragma once

#include <memory>
#include <type_traits>
#include <utility>

namespace NCPA {
    /**
     * @brief Abstract base interface providing polymorphic cloning methods.
     *
     * Inherit an abstract hierarchy root from @c CloneBase<AbstractBase> so
     * that concrete subclasses inheriting from @ref Cloneable can produce
     * @c std::unique_ptr<BASE> copies polymorphically.
     *
     * @tparam BASE The root base class of the polymorphic hierarchy.
     */
    template<typename BASE>
    class CloneBase {
        public:
            /** @brief The root base type returned by cloning operations. */
            using BaseType = BASE;

            /** @brief Default constructor. */
            CloneBase()                             = default;

            /** @brief Virtual destructor. */
            virtual ~CloneBase()                    = default;

            /**
             * @brief Creates a polymorphic deep copy of this object.
             * @return A @c std::unique_ptr<BASE> owning a copy-constructed
             *         instance of the dynamic type.
             */
            virtual std::unique_ptr<BASE> clone() const         = 0;

            /**
             * @brief Creates a default-constructed instance of this object's
             *        dynamic type.
             * @return A @c std::unique_ptr<BASE> owning a default-constructed
             *         instance of the dynamic type.
             */
            virtual std::unique_ptr<BASE> default_clone() const = 0;

        protected:
            CloneBase( const CloneBase& )                = default;
            CloneBase( CloneBase&& ) noexcept            = default;
            CloneBase& operator=( const CloneBase& )     = default;
            CloneBase& operator=( CloneBase&& ) noexcept = default;
    };

    /**
     * @brief Concrete base class providing default polymorphic cloning for a
     *        non-abstract hierarchy root.
     *
     * Use @c ConcreteCloneBase<Base> instead of @ref CloneBase when the root
     * base class itself is instantiable.
     *
     * @tparam BASE The concrete root base class of the hierarchy.
     */
    template<typename BASE>
    class ConcreteCloneBase : public CloneBase<BASE> {
        public:
            /** @brief Default constructor. */
            ConcreteCloneBase()                                     = default;

            /** @brief Virtual destructor. */
            virtual ~ConcreteCloneBase()                            = default;

            /** @brief Copy constructor. */
            ConcreteCloneBase( const ConcreteCloneBase<BASE>& )     = default;

            /** @brief Move constructor. */
            ConcreteCloneBase( ConcreteCloneBase<BASE>&& ) noexcept = default;

            /**
             * @brief Copy assignment operator.
             * @return Reference to this object.
             */
            ConcreteCloneBase& operator=( const ConcreteCloneBase<BASE>& )
                = default;

            /**
             * @brief Move assignment operator.
             * @return Reference to this object.
             */
            ConcreteCloneBase& operator=( ConcreteCloneBase<BASE>&& ) noexcept
                = default;

            /**
             * @brief Creates a polymorphic copy of the concrete base object.
             * @return A @c std::unique_ptr<BASE> owning a copy-constructed
             *         @p BASE instance.
             */
            std::unique_ptr<BASE> clone() const override {
                return std::make_unique<BASE>(
                    static_cast<const BASE&>( *this ) );
            }

            /**
             * @brief Creates a default-constructed @p BASE instance.
             * @return A @c std::unique_ptr<BASE> owning a default-constructed
             *         @p BASE instance.
             */
            std::unique_ptr<BASE> default_clone() const override {
                return std::make_unique<BASE>();
            }
    };

    /**
     * @brief CRTP mixin implementing @ref CloneBase::clone() and
     *        @ref CloneBase::default_clone() for a concrete derived class.
     *
     * Inherit a concrete derived class from
     * @c Cloneable<Derived, ImmediateParent>, where @p BASE_OR_INTERFACE is the
     * immediate parent class in the hierarchy (which transitively inherits from
     * @ref CloneBase). @p DERIVED must be copy-constructible and
     * default-constructible.
     *
     * @tparam DERIVED Concrete derived class being defined.
     * @tparam BASE_OR_INTERFACE Immediate parent class or interface that
     *         exposes @c BaseType via @ref CloneBase.
     */
    template<typename DERIVED, typename BASE_OR_INTERFACE>
    class Cloneable : public BASE_OR_INTERFACE {
        public:
            /** @brief Alias for this @c Cloneable specialization. */
            using cloneable_type = Cloneable<DERIVED, BASE_OR_INTERFACE>;
            using cloneable_t [[deprecated( "Use cloneable_type" )]]
            = cloneable_type;
            /** @brief Root base class type exposed by @p BASE_OR_INTERFACE. */
            using base_type = typename BASE_OR_INTERFACE::BaseType;
            /** @brief Smart pointer type returned by cloning methods. */
            using clone_ptr = std::unique_ptr<base_type>;

            /**
             * @brief Forwarding constructor passing arguments to
             *        @p BASE_OR_INTERFACE.
             * @tparam Args Parameter pack of constructor argument types.
             * @param args Arguments forwarded to the @p BASE_OR_INTERFACE
             *        constructor.
             */
            template<typename... Args,
                     typename = std::enable_if_t<
                         !( sizeof...( Args ) == 1
                            && ( std::is_base_of_v<cloneable_type,
                                                   std::decay_t<Args>>
                                 || ... ) )>>
            explicit Cloneable( Args&&... args ) :
                BASE_OR_INTERFACE( std::forward<Args>( args )... ) {}

            /** @brief Virtual destructor. */
            virtual ~Cloneable() = default;

            /**
             * @brief Copy constructor.
             * @param other Instance to copy from.
             */
            Cloneable( const cloneable_type& other ) = default;

            /**
             * @brief Move constructor.
             * @param other Instance to move from.
             */
            Cloneable( cloneable_type&& other ) noexcept = default;

            /**
             * @brief Copy assignment operator.
             * @param other Instance to copy from.
             * @return Reference to this object.
             */
            cloneable_type& operator=( const cloneable_type& other ) = default;

            /**
             * @brief Move assignment operator.
             * @param other Instance to move from.
             * @return Reference to this object.
             */
            cloneable_type& operator=( cloneable_type&& other ) noexcept
                = default;

            /**
             * @brief Swaps two @c Cloneable instances by swapping their
             *        @p BASE_OR_INTERFACE subobjects.
             * @param a First instance to swap.
             * @param b Second instance to swap.
             */
            friend void swap( cloneable_type& a, cloneable_type& b ) noexcept {
                using std::swap;
                swap( static_cast<BASE_OR_INTERFACE&>( a ),
                      static_cast<BASE_OR_INTERFACE&>( b ) );
            }

            /**
             * @brief Creates a polymorphic copy of the derived object.
             * @return A @ref clone_ptr owning a copy-constructed @p DERIVED
             *         instance.
             */
            clone_ptr clone() const override {
                return std::make_unique<DERIVED>(
                    *static_cast<const DERIVED *>( this ) );
            }

            /**
             * @brief Creates a default-constructed instance of @p DERIVED.
             * @return A @ref clone_ptr owning a default-constructed @p DERIVED
             *         instance.
             */
            clone_ptr default_clone() const override {
                static_assert(
                    std::is_default_constructible_v<DERIVED>,
                    "Cloneable classes must have a default constructor" );
                return std::make_unique<DERIVED>();
            }
    };

    /**
     * @brief Type trait checking whether @p U has a @c clone() const method
     *        whose return value is convertible to @c std::unique_ptr<Base>.
     * @tparam U Type to test for cloneability.
     * @tparam Base Target base class for the returned @c std::unique_ptr.
     */
    template<typename U, typename Base, typename = void>
    struct can_clone_to : std::false_type {};

    /**
     * @brief Specialization of @ref can_clone_to when @c const @p U supports
     *        @c clone().
     * @tparam U Type to test for cloneability.
     * @tparam Base Target base class for the returned @c std::unique_ptr.
     */
    template<typename U, typename Base>
    struct can_clone_to<
        U, Base, std::void_t<decltype( std::declval<const U&>().clone() )>>
        : std::is_convertible<decltype( std::declval<const U&>().clone() ),
                              std::unique_ptr<Base>> {};

    /**
     * @brief Convenience variable template for `can_clone_to`.
     * @tparam U Type to test for cloneability.
     * @tparam Base Target base class for the returned @c std::unique_ptr.
     */
    template<typename U, typename Base>
    inline constexpr bool can_clone_to_v = can_clone_to<U, Base>::value;
}  // namespace NCPA
