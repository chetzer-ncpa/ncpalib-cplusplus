#pragma once

// Example:
// #include <iostream>
//
// enum class SolverType { CG = 0, GMRES = 1, BiCGSTAB = 2 };
//
// class Solver : public Configurable<Solver> {};
//
// int main() {
//     Solver solver;
//     solver.config().set( "iterations", int64_t { 100 } );
//     solver.config().set( "weights", std::vector<int64_t> { 1, 2, 3, 4 } );
//     solver.config().set( "method", int64_t( SolverType::GMRES ) );
//
//     auto iterations = solver.config().get<double>( "iterations" );
//     auto weights = solver.config().get<std::vector<double>>( "weights" );
//     auto method = solver.config().get<SolverType>( "method" );
//
//     std::cout << iterations << '\n';
//
//     for (double x : weights) {
//         std::cout << x << ' ';
//     }
//
//     std::cout << '\n';
// }

#include "NCPA/configuration/Configurable.hpp"
#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
#include "NCPA/configuration/Parameter.hpp"
