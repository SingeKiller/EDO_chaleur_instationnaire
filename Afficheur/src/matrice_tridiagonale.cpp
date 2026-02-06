#include "matrice_tridiagonale.hpp"
#include <iostream>
#include <fstream>
#include <cmath>

// Constructeurs
MatriceTridiagonale::MatriceTridiagonale(){
    this->a = 0.0;
    this->b = 0.0;
    this->c = 0.0;
    this->n = 0;
    this->h = 0.0;
    this->mu = 0.0;
    this->alpha =1.0;
} 

MatriceTridiagonale::MatriceTridiagonale(int taille, double pas, double coefficient_mu, double alpha){
    if (taille <= 0 or pas <= 0.0 or coefficient_mu <= 0.0 or alpha <= 0.0) {
        std::cerr << "Les paramètres doivent être positifs" << std::endl;
        exit(EXIT_FAILURE);
    }

    this->n = taille;
    this->h = pas;
    this->mu = coefficient_mu;
    this->alpha = alpha;
    double coeff = this->mu / (this->h * this->h);
    this->a = -coeff;   // sous-diagonale
    this->b = 2.0 * coeff;   // diagonale principale
    this->c = -coeff;   // sur-diagonale
}


// opérations vectorielles
std::vector<double> MatriceTridiagonale::addition(const std::vector<double>& u, const std::vector<double>& v) {
    if (u.size() != v.size()) {
        std::cerr << "Dimensions incompatibles" << std::endl;
        EXIT_FAILURE;
    }
    std::vector<double> resultat(u.size());
    for (size_t i = 0; i < u.size(); i++) {
        resultat[i] = u[i] + v[i];
    }
    return resultat;
}

std::vector<double> MatriceTridiagonale::soustraction(const std::vector<double>& u, const std::vector<double>& v) {
    if (u.size() != v.size()) {
        std::cerr << "Dimensions incompatibles" << std::endl;
        EXIT_FAILURE;
    }
    
    std::vector<double> resultat(u.size());
    for (size_t i = 0; i < u.size(); i++) {
        resultat[i] = u[i] - v[i];
    }
    return resultat;
}

std::vector<double> MatriceTridiagonale::multiplication(const std::vector<double>& v, double scalaire) {
    std::vector<double> resultat(v.size());
    for (size_t i = 0; i < v.size(); i++) {
        resultat[i] = v[i] * scalaire;
    }
    return resultat;
}

std::vector<double> MatriceTridiagonale::produitMatVec(const std::vector<double>& x) const {
    if (x.size() != size_t(n)) {
        std::cerr << "erreur de dimension" << std::endl;
        exit(1);
    }
    
    std::vector<double> y(n, 0.0);
    y[0] = this->b * x[0] + this->c * x[1];
    for (int i = 1; i < n - 1; i++) {
        y[i] = this->a * x[i-1] + this->b * x[i] + this->c * x[i+1];
    }
    y[n-1] = this->a * x[n-2] + this->b * x[n-1];
    return y;
}

// Méthode du gradient conjuguée
std::vector<double> MatriceTridiagonale::gradientConjugue(const std::vector<double>& b_vec, const std::vector<double>& x0,double tol,int maxIter) const {

    if (b_vec.size() != size_t(n) or x0.size() != size_t(n)) {
        std::cerr << "Dimensions incompatibles" << std::endl;
        exit(1);
    }
    
    std::vector<double> x = x0;  // Solution courante
    std::vector<double> r = soustraction(b_vec, produitMatVec(x));  // reste initial
    std::vector<double> p = r;   // pente de la recherche
    double rsold = produitScalaire(r, r);
    
    for (int iter = 0; iter < maxIter; iter++) {
        // Test de convergence
        if (std::sqrt(rsold) < tol) {
            // Convergence atteinte
            break;
        }
        
        std::vector<double> Ap = produitMatVec(p);
        double pAp = produitScalaire(p, Ap);
        
        if (std::abs(pAp) < 1e-15) {
            return x;
        }
        
        double alpha = rsold / pAp;
        
        // Mise à jour de la solution et du résidu
        x = addition(x, multiplication(p, alpha));
        r = soustraction(r, multiplication(Ap, alpha));
        
        // Calcul du reste nouveau
        double rsnew = produitScalaire(r, r);
        
        // Calcul du coefficient beta
        double beta = rsnew / rsold;
        p = addition(r, multiplication(p, beta));
        rsold = rsnew; // Mise à jour de rsold
    }
    
    return x;
}

std::vector<double> MatriceTridiagonale::EquationChaleur1D(const std::vector<double>& u0,double T_final, int& nb_pas) const {
    if (u0.size() != static_cast<size_t>(n)) {
        std::cerr << "Taille du vecteur u0 incompatible" << std::endl;
        exit(1);
    }
    
    double dt = calculerPasTemps() * (2.0 / alpha);  // on le prends plus grands exprès
    nb_pas = std::ceil(T_final / dt);
    dt = T_final / nb_pas; // idem on force la valeur à la fin 

    double coeff = dt * mu / (h * h);
    double sousdiag = -coeff;           
    double diag = 1.0 + 2.0 * coeff; 
    double surdiag = -coeff;           
    
    // Création d'une matrice tridiagonale temporaire
    MatriceTridiagonale A(n, h, mu, alpha);
    // Modifier les coefficients pour le schéma implicite
    A.a = sousdiag;
    A.b = diag;
    A.c = surdiag;
    
    std::vector<double> u = u0;

    const double tol_gc = 1e-10;
    const int maxIter_gc = std::max(500, 10 * n);

    for (int i = 0; i < nb_pas; i++){
        u = A.gradientConjugue(u, u, tol_gc, maxIter_gc);
    }

    return u;
}

// Opérations vectorielles utilitaires
double MatriceTridiagonale::produitScalaire(const std::vector<double>& u, const std::vector<double>& v) {
    if (u.size() != v.size()) {
        std::cerr << "erreur de dimension" << std::endl;
        exit(1);
    }
    
    double resultat = 0.0;
     
    for (size_t i = 0; i < u.size(); i++) {
        resultat += u[i] * v[i];
    }
    return resultat;
}
