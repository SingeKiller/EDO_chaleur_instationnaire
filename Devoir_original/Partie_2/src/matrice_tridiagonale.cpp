#include "matrice_tridiagonale.hpp"
#include <iostream>
#include <fstream>
#include <cmath>
#include <stdexcept>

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
    if (taille <= 0 || pas <= 0.0 || coefficient_mu <= 0.0 || alpha <= 0.0) {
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
    if (x.size() != static_cast<size_t>(n)) {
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

// Méthode gradient à pas simple
std::vector<double> MatriceTridiagonale::gradientPasSimple(
    const std::vector<double>& b_vec, 
    const std::vector<double>& x0, 
    double rho, 
    double tol, 
    int maxIter) const {
    
    if (b_vec.size() != static_cast<size_t>(n) || x0.size() != static_cast<size_t>(n)) {
        std::cerr << "Dimensions incompatibles" << std::endl;
        exit(1);
    }
    
    std::vector<double> x = x0;  // Solution courante
    
    for (int iter = 0; iter < maxIter; iter++) {
        // Calcul du reste: r = b - Ax
        std::vector<double> Ax = produitMatVec(x);
        std::vector<double> r = soustraction(b_vec, Ax);
        
        // Teste de convergence
        double norme_r = norme(r);
        if (norme_r < tol) {
            // Convergence atteinte
            break;
        }

        // Mise à jour : x = x + rho * r
        x = addition(x, multiplication(r, rho));
    }
    return x;
}

// Méthode gradient à pas optimal
std::vector<double> MatriceTridiagonale::gradientPasOptimal(const std::vector<double>& B, const std::vector<double>& x0, double tol, int maxIter) const {
    
    if (B.size() != static_cast<size_t>(n) || x0.size() != static_cast<size_t>(n)) {
        std::cerr << "Dimensions incompatibles" << std::endl;
        exit(1);
    }
    
    std::vector<double> x = x0;  // Solution courante
    
    for (int iter = 0; iter < maxIter; iter++) {
        //Calcul du reste : r = b - Ax
        std::vector<double> Ax = produitMatVec(x);
        std::vector<double> r = soustraction(B, Ax);
        
        // Test de convergence
        double norme_r = norme(r);
        if (norme_r < tol) {
            break; // car on atteint la convergence
        }
        
        //Calcul du pas optimal avec la formule de rho.
        std::vector<double> Ar = produitMatVec(r);
        double r_dot_r = produitScalaire(r, r);
        double r_dot_Ar = produitScalaire(r, Ar);
        
        if (std::abs(r_dot_Ar) < 1e-15) {
            return x;
        }
        
        double rho = r_dot_r / r_dot_Ar;
        x = addition(x, multiplication(r, rho));
    }
    
    return x;
}

// Méthode du gradient conjuguée
std::vector<double> MatriceTridiagonale::gradientConjugue(const std::vector<double>& b_vec, const std::vector<double>& x0,double tol,int maxIter) const {

    if (b_vec.size() != static_cast<size_t>(n) || x0.size() != static_cast<size_t>(n)) {
        throw std::invalid_argument("Dimensions incompatibles");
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

std::vector<double> MatriceTridiagonale::EquationChaleurItérative(const std::vector<double>& u0,double T_final, int& nb_pas)const {
    if (u0.size() != static_cast<size_t>(n)) {
        std::cerr << "Taille du vecteur u0 incompatible" << std::endl;
    }
    
    // Calcul du pas de temps
    double dt = calculerPasTemps(); // on le calcule dans le hpp car très court 
    nb_pas = std::ceil(T_final / dt); // je prends ici le plus petit entier supérieur
    dt = T_final / nb_pas; //on force la bonne valeur de dt .    
    std::vector<double> u = u0;
    double coeff = dt / (h * h);
    
    for (int i = 0; i < nb_pas; i++) {
        //
        std::vector<double> u_new(n);
        // Conditions aux limites
        u_new[0] = u[0] + mu * coeff * (0.0 - 2.0 * u[0] + u[1]);
        // Itération pour les points intérieurs
        for (int j = 1; j < n - 1; j++) {
            u_new[j] = u[j] + mu * coeff * (u[j-1] - 2.0 * u[j] + u[j+1]);
        }
        // Condition aux limites
        u_new[n-1] = u[n-1] + mu * coeff * (u[n-2] - 2.0 * u[n-1] + 0.0);
        u = u_new;
    }
    
    return u;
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

// export fichier pour du gnuplot
void MatriceTridiagonale::exporterSolution(const std::vector<double>& u,const std::string& filename) const {
    if (u.size() != n) {
        std::cerr << "taille du vecteur incompatible" << std::endl;
        exit(1);
    }
    
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "fichier non ouvrable " << filename << std::endl;
        exit(1);
    }
    file << "x\tu(x)\n"; //\t pour tabulation et \n pour retour a la ligne
    file << "0.0\t0.0\n";  // Condition limite gauche
    
    for (int i = 0; i < n; i++) {
        double x = (i + 1) * h;
        file << x << "\t" << u[i] << "\n";
    }
    
    file << "1.0\t0.0\n";  // Condition limite droite
    file.close();
    
}

// Export de l'évolution temporelle
void MatriceTridiagonale::exporterEvolutionTemporelle(const std::vector<double>& u0, double T_final,const std::string& filename,bool explicite) const {
    if (u0.size() != n) {
       std::cerr << "Taille du vecteur u0 incompatible" << std::endl;
       exit(1);
    }
    
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "fichier non ouvrable " << filename << std::endl;
        return;
    }
    
    double dt = calculerPasTemps();

    if (!explicite) {
        dt *= (2.0 / alpha);
    }

    int nb_pas = std::ceil(T_final / dt);
    dt = T_final / nb_pas;
    // Nombre d'images à enregistrer
    int nb_image = 11;  // t=0, 0.1*T, 0.2*T, ..., T
    int pas_image = std::max(1, nb_pas / (nb_image - 1));
    
    // En-tête
    file << "Evolution au cour du temps de u(t,x)\n";
    file << "Colonnes : x  u(t=0)  u(t=t1)  u(t=t2)  ...  u(t=T_final)\n";
    
    // Calcul des snapshots
    std::vector<std::vector<double>> image;
    image.push_back(u0); 
    std::vector<double> u = u0;
    double coeff = dt / (h * h);
    
    // Coefficients pour Equation Chaleur 1D
    MatriceTridiagonale* A = nullptr;
    const double tol_gc = 1e-10;
    const int maxIter_gc = std::max(500, 10 * n);
    if (!explicite) {
        double coeff_impl = dt * mu / (h * h);
        A = new MatriceTridiagonale(n, h, mu, alpha);
        A->a = -coeff_impl;
        A->b = 1.0 + 2.0 * coeff_impl;
        A->c = -coeff_impl;
    }
    
    for (int k = 0; k < nb_pas; k++) {
        if (explicite) {
            // pour Itérative
            std::vector<double> u_new(n);
            u_new[0] = u[0] + mu * coeff * (0.0 - 2.0 * u[0] + u[1]);
            for (int i = 1; i < n - 1; i++) {
                u_new[i] = u[i] + mu * coeff * (u[i-1] - 2.0 * u[i] + u[i+1]);
            }
            u_new[n-1] = u[n-1] + mu * coeff * (u[n-2] - 2.0 * u[n-1] + 0.0);
            u = u_new;
        } else {

            // Equation Chaleur 1D
            u = A->gradientConjugue(u, u, tol_gc, maxIter_gc);
        }
        
        // Enregistrer snapshot
        if ((k + 1) % pas_image == 0 or k == nb_pas - 1) {
            image.push_back(u);
        }
    }
    
    if (A) delete A; // Libération de la mémoire
    
    // Écriture dans le fichier
    for (int i = -1; i <= n; i++) {
        double x = (i + 1) * h;
        if (i == -1) x = 0.0;
        if (i == n) x = 1.0;
        
        file << x;
        
        for (const auto& snap : image) {
            if (i == -1 || i == n) {
                file << "\t0.0";  
            } else {
                file << "\t" << snap[i];
            }
        }
        file << "\n";
    }
    
    file.close();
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

double MatriceTridiagonale::norme(const std::vector<double>& v) {
    return std::sqrt(produitScalaire(v, v));
}
 
// Norme du max d'un vecteur
double MatriceTridiagonale::normeMax(const std::vector<double>& v) {
    if (v.empty()) {
        return 0.0;
    }
    
    double max_val = std::abs(v[0]);
    for (size_t i = 1; i < v.size(); i++) {
        double valeur_absolue = std::abs(v[i]);
        if (valeur_absolue > max_val) {
            max_val = valeur_absolue;
        }
    }
    return max_val;
}

// Calcul de l'erreur en norme du max entre solution exacte et approchée
double MatriceTridiagonale::erreurNormeMax(const std::vector<double>& u_exact,const std::vector<double>& u_approx) {

    if (u_exact.size() != u_approx.size()) {
        std::cerr << "Les vecteurs doivent avoir la même taille pour calculer l'erreur" << std::endl;
        exit(1);
    }
    std::vector<double> diff = soustraction(u_exact, u_approx);
    return normeMax(diff);
}


// Affichage
void MatriceTridiagonale::afficher() const {
    for (int i = 0; i < n; i++) {
        std::cout << "[";
        for (int j = 0; j < n; j++) {
            if (i == j) {
                std::cout << b;
            } else if (j == i - 1) {
                std::cout << a;
            } else if (j == i + 1) {
                std::cout << c;
            } else {
                std::cout << 0.0;
            }
            if (j < n - 1) std::cout << " ";
        }
        std::cout << "]" << std::endl;
    }
}
