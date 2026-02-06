#pragma once

#include <iostream>
#include <vector>
#include <cmath>

class MatriceTridiagonale {
private:
    double a;              // coefficient sous-diagonale (constant)
    double b;              // coefficient diagonale principale( constant)
    double c;              // coefficient sur-diagonale(constant)
    int n;                 // taille de la matrice
    double h;              // pas de discrétisation (delta(x))
    double mu;             // coefficient de diffusion
    double alpha;          // delta(t) =alpha*h²/(2*mu)

public:

    // Constructeur
    MatriceTridiagonale();
    MatriceTridiagonale(int taille, double pas, double mu, double alpha = 1.0);

    // Opérateur pratique
    static std::vector<double> addition(const std::vector<double>& u,const std::vector<double>& v);
    static std::vector<double> soustraction(const std::vector<double>& u,const std::vector<double>& v);
    static std::vector<double> multiplication(const std::vector<double>& v, double scalaire);
    std::vector<double> produitMatVec(const std::vector<double>& x) const;
    
    // Calcul du pas de temps
    double calculerPasTemps() const { return alpha * h * h / (2.0 * mu); }
    
    //Méthodes de résolution
    std::vector<double> gradientConjugue(const std::vector<double>& b,const std::vector<double>& x0,double tol = 1e-10,int maxIter = 1000) const;
    
    //Equation de chaleur 1D
    std::vector<double> EquationChaleur1D(const std::vector<double>& u0, double T_final, int& nb_pas) const;
    
    // Opérations vectorielles
    static double produitScalaire(const std::vector<double>& u, const std::vector<double>& v);
};
