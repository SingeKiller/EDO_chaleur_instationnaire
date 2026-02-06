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
    
    // les get pratique
    int getTaille() const { return n; }
    double getH() const { return h; }
    double getMu() const { return mu; }
    double getAlpha() const { return alpha; }
    double getsous_diag() const { return a; }
    double getdiag() const { return b; }
    double getsur_diag() const { return c; }


    // Opérateur pratique
    static std::vector<double> addition(const std::vector<double>& u,const std::vector<double>& v);
    static std::vector<double> soustraction(const std::vector<double>& u,const std::vector<double>& v);
    static std::vector<double> multiplication(const std::vector<double>& v, double scalaire);
    std::vector<double> produitMatVec(const std::vector<double>& x) const;
    
    // Calcul du pas de temps
    double calculerPasTemps() const { return alpha * h * h / (2.0 * mu); }
    
    
    //Méthodes : reprise de ma classe Matrice et adapter si besoin.
    std::vector<double> gradientPasSimple(const std::vector<double>& b,const std::vector<double>& x0,double rho,double tol = 1e-10,int maxIter = 1000) const;
    std::vector<double> gradientPasOptimal(const std::vector<double>& b,const std::vector<double>& x0,double tol = 1e-10,int maxIter = 1000) const;
    std::vector<double> gradientConjugue(const std::vector<double>& b,const std::vector<double>& x0,double tol = 1e-10,int maxIter = 1000) const;
    
   
    //Equation Itératif et Solver 1D
    std::vector<double> EquationChaleurItérative(const std::vector<double>& u0, double T_final, int& nb_pas) const;
    std::vector<double> EquationChaleur1D(const std::vector<double>& u0, double T_final, int& nb_pas) const;
    
    //sorti pour du gnuplot ( fichier text horrible à utiliser et il n'y pas de texte couleur... pour l'IDE)
    void exporterSolution(const std::vector<double>& u, const std::string& filename) const;
    void exporterEvolutionTemporelle(const std::vector<double>& u0, double T_final,const std::string& filename, bool explicite = true) const;
    
    // Opérations vectorielles classique ( reprise des TD de CPP)
    static double produitScalaire(const std::vector<double>& u, const std::vector<double>& v);
    static double norme(const std::vector<double>& v);
    static double normeMax(const std::vector<double>& v);
    static double erreurNormeMax(const std::vector<double>& u_exact, const std::vector<double>& u_approx);


    // Affichage
    void afficher() const;
};
