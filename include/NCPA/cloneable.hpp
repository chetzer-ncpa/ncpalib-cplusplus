/**
 * NCPA Cloneable interface
 * @version 1.0.0
 * @author Claus Hetzer
 * @date 2026-09-29
 *
 * Implements a generic base for cloneable members.
 *
 * Conceptually, this library is used when you have a pure virtual base class
 * and a number of derived classes that you want to be polymorphic with that
 * class.  The base class should inherit from CloneBase thus:
 *
 * class AbstractBase : public CloneBase<AbstractBase> {};
 *
 * If it so happens that the base class is not pure virtual, use
 * ConcreteCloneBase instead of CloneBase.
 *
 * Concrete derived classes should then inherit from Cloneable (pure virtual
 * derived classes do not need to do anything special):
 *
 * class Derived : public Cloneable<Derived,Parent> {}
 *
 * where Parent is the immediate parent class, not the overall base class. This
 * allows for all necessary constructor arguments, methods, etc. to be
 * inherited properly.  Derived classes will have two methods available through
 * the interface:
 *
 * std::unique_ptr<AbstractBase> clone() const;
 * std::unique_ptr<AbstractBase> default_clone() const;
 *
 * The clone() method returns a unique_ptr to the base class containing a new
 * instance of the derived class (using its copy constructor). The
 * default_clone does the same except it uses the default constructor to create
 * the copy.  All Cloneable and CloneBase classes must be default-constructible
 * to enable this.
 */
#pragma once

#include <memory>
#include <type_traits>
#include <utility>

namespace NCPA {
    template<typename BASE>
    class CloneBase {
        public:
            using BaseType = BASE;
            CloneBase()                             = default;
            virtual ~CloneBase()                    = default;
            virtual std::unique_ptr<BASE> clone() const         = 0;
            virtual std::unique_ptr<BASE> default_clone() const = 0;

        protected:
            CloneBase( const CloneBase& )                = default;
            CloneBase( CloneBase&& ) noexcept            = default;
            CloneBase& operator=( const CloneBase& )     = default;
            CloneBase& operator=( CloneBase&& ) noexcept = default;
    };

    template<typename BASE>
    class ConcreteCloneBase : public CloneBase<BASE> {
        public:
            ConcreteCloneBase()                                     = default;
            virtual ~ConcreteCloneBase()                            = default;
            ConcreteCloneBase( const ConcreteCloneBase<BASE>& )     = default;
            ConcreteCloneBase( ConcreteCloneBase<BASE>&& ) noexcept = default;
            ConcreteCloneBase& operator=( const ConcreteCloneBase<BASE>& )
                = default;
            ConcreteCloneBase& operator=( ConcreteCloneBase<BASE>&& ) noexcept
                = default;

            std::unique_ptr<BASE> clone() const override {
                return std::make_unique<BASE>(
                    static_cast<const BASE&>( *this ) );
            }

            std::unique_ptr<BASE> default_clone() const override {
                return std::make_unique<BASE>();
            }
    };

    template<typename DERIVED, typename BASE_OR_INTERFACE>
    class Cloneable : public BASE_OR_INTERFACE {
        public:
            using cloneable_type = Cloneable<DERIVED, BASE_OR_INTERFACE>;
            using cloneable_t [[deprecated( "Use cloneable_type" )]]
            = cloneable_type;
            using base_type = typename BASE_OR_INTERFACE::BaseType;
            using clone_ptr = std::unique_ptr<base_type>;

            template<typename... Args,
                     typename = std::enable_if_t<
                         !( sizeof...( Args ) == 1
                            && ( std::is_base_of_v<cloneable_type,
                                                   std::decay_t<Args>>
                                 || ... ) )>>
            explicit Cloneable( Args&&... args ) :
                BASE_OR_INTERFACE( std::forward<Args>( args )... ) {}

            virtual ~Cloneable() = default;
            Cloneable( const cloneable_type& other ) = default;
            Cloneable( cloneable_type&& other ) noexcept = default;
            cloneable_type& operator=( const cloneable_type& other ) = default;
            cloneable_type& operator=( cloneable_type&& other ) noexcept
                = default;

            friend void swap( cloneable_type& a, cloneable_type& b ) noexcept {
                using std::swap;
                swap( static_cast<BASE_OR_INTERFACE&>( a ),
                      static_cast<BASE_OR_INTERFACE&>( b ) );
            }

            clone_ptr clone() const override {
                return std::make_unique<DERIVED>(
                    *static_cast<const DERIVED *>( this ) );
            }

            clone_ptr default_clone() const override {
                static_assert(
                    std::is_default_constructible_v<DERIVED>,
                    "Cloneable classes must have a default constructor" );
                return std::make_unique<DERIVED>();
            }
    };

    template<typename U, typename Base, typename = void>
    struct can_clone_to : std::false_type {};

    template<typename U, typename Base>
    struct can_clone_to<
        U, Base, std::void_t<decltype( std::declval<const U&>().clone() )>>
        : std::is_convertible<decltype( std::declval<const U&>().clone() ),
                              std::unique_ptr<Base>> {};

    template<typename U, typename Base>
    inline constexpr bool can_clone_to_v = can_clone_to<U, Base>::value;
}  // namespace NCPA
