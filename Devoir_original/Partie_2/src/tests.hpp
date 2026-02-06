#pragma once

// Regroupe les "tests" du devoir en fonctions appelables depuis un unique main.

void test_equation_chaleur();
void test_comparaison();
void test_stabilité();
void test_precision();
std::vector<double> conditionInitiale(int n, double h);
std::vector<double> solutionExacte(int n, double h, double mu, double T);
auto G(double x, double coef, double denom);