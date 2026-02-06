#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <cmath>
#include "matrice.hpp"

// Constructeurs
Matrice::Matrice(){
    lignes = 0;
    colonnes = 0;
    donnees = {};
}
Matrice::Matrice(int ligne, int colonne){
    if (ligne < 0 or colonne <0 ){
        std::cerr<<"Erreur : les dimensions doivent etre positives"<<std::endl;
        exit(1);
    }
    lignes = ligne;
    colonnes = colonne;
    donnees = std::vector<std::vector<double>>(ligne, std::vector<double>(colonne, 0.0));
}

// Opérateur Addition
Matrice Matrice::operator+(const Matrice& autre) const {
    if ( lignes != autre.lignes or colonnes != autre.colonnes ) {
        std::cerr<<"Les dimensions des matrices ne correspondent pas "<<std::endl;
        exit(1);
    }
    Matrice resultat(lignes,colonnes);
    for (int i = 0; i < lignes;i++){
        for ( int j = 0 ; j < colonnes ; j++){
            resultat.donnees[i][j]=donnees[i][j]+autre.donnees[i][j];
        }
    }
    return resultat;
}

// Opérateur Multiplication
Matrice Matrice::operator*(const Matrice& autre) const {
    if (colonnes != autre.lignes){
        std::cerr<<"Les dimensions des matrices ne correspondent pas "<<std::endl;
        exit(1);
    }
    Matrice resultat(lignes, autre.colonnes);  // Correction : autre.colonnes, pas colonnes
    for (int i = 0; i < lignes;i++){
        for ( int j = 0 ; j < autre.colonnes ; j++){
            double sum = 0.0;
            for (int k = 0 ; k < colonnes ; k++){  // Correction : colonnes, pas autre.colonnes
                sum = sum + donnees[i][k] * autre.donnees[k][j];
            }
            resultat.donnees[i][j] = sum;
        }
    }
    return resultat;
}

// Opérateur Soustraction
Matrice Matrice::operator-(const Matrice& autre) const {
    if (lignes != autre.lignes or colonnes != autre.colonnes){
        std::cerr<<"Les dimensions des matrices sont differents"<<std::endl;
        exit(1);
    }
    Matrice resultat(lignes,colonnes);
    for (int i = 0; i <lignes ; i++){
        for (int j = 0; j<colonnes ; j++){
            resultat.donnees[i][j]=donnees[i][j]-autre.donnees[i][j]; 
        }
    }
    return resultat;
}

// Opérateur Multiplication par un scalaire
Matrice Matrice::operator*(double scalaire) const {
    Matrice resultat ( lignes , colonnes);
    for ( int i = 0 ; i < lignes ; i++){
        for ( int j = 0 ; j < colonnes ; j++){
            resultat.donnees[i][j]=donnees[i][j]*scalaire; 
        }
    }
    return resultat;
}

Matrice Matrice::operator/(double scalaire) const {
    return (*this) * (1.0/scalaire);
}



// Accès aux éléments 
double& Matrice::operator()(int i , int j){
    if (i < 0 || i >= lignes || j < 0 || j >= colonnes) {
        std::cerr << "Indices hors limites" << std::endl;
        exit(1);
    }
    return donnees[i][j];
}


//const pour lecture seule
const double& Matrice::operator()(int i , int j) const {
    if (i < 0 or i >= lignes or j < 0 or j >= colonnes) {
        std::cerr << "Indices hors limites" << std::endl;
        exit(1);
    }
    return donnees[i][j];
}


// Teste //

bool Matrice::Symetrique() const{
    // Vérification basique de la symétrie
    Matrice temp = this->transpose();
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            if (std::abs(donnees[i][j] - temp.donnees[i][j]) > 1e-10) {
                return false; // Pas symétrique
            }
        }
    }        
    return true;
}

bool Matrice::Carree() const{
    return lignes == colonnes;
}

bool Matrice::Identite() const{
    if (!Carree()) return false;
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            if (i == j && std::abs(donnees[i][j] - 1.0) > 1e-10) {
                return false;
            } else if (i != j && std::abs(donnees[i][j]) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

bool Matrice::Nulle() const{
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            if (std::abs(donnees[i][j]) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

bool Matrice::Diagonale() const{
    if (!Carree()) return false;
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            if (i != j && std::abs(donnees[i][j]) > 1e-10) {
                return false;
            }
        }
    }
    return true;
} 

bool Matrice::TriangulaireSup() const{
    if (!Carree()) return false;
    for (int i = 1; i < lignes; i++) {
        for (int j = 0; j < i; j++) {
            if (std::abs(donnees[i][j]) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

bool Matrice::TriangulaireInf() const{
    if (!Carree()) return false;
    for (int i = 0; i < lignes - 1; i++) {
        for (int j = i + 1; j < colonnes; j++) {
            if (std::abs(donnees[i][j]) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

bool Matrice::PositiveDefinie() const{
    if (!Carree() || !Symetrique()) return false;

    for (int k = 1; k <= lignes; k++) {
        Matrice sousMatrice(k, k);
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < k; j++) {
                sousMatrice.donnees[i][j] = donnees[i][j];
            }
        }
        double det = sousMatrice.determinant();
        if (det <= 1e-10) {
            return false;
        }
    }
    return true;
}


// calcul //
double Matrice::determinant() const {
    if (lignes != colonnes) {
        throw std::invalid_argument("Le déterminant n'est défini que pour les matrices carrées");
    }

    if (lignes == 1) return donnees[0][0];
    if (lignes == 2) return donnees[0][0] * donnees[1][1] - donnees[0][1] * donnees[1][0];

    // Pivot de Gauss
    Matrice temp = *this;
    double det = 1.0;

    for (int i = 0; i < lignes; i++) {
        int pivot = i;

        for (int k = i + 1; k < lignes; k++) {
            if (std::abs(temp.donnees[k][i]) > std::abs(temp.donnees[pivot][i])) {
                pivot = k;
            }
        }
        if (std::abs(temp.donnees[pivot][i]) < 1e-10) {
            return 0.0;
        }
        if (pivot != i) {
            std::swap(temp.donnees[i], temp.donnees[pivot]);
            det *= -1;
        }
        det *= temp.donnees[i][i];
        // Élimination
        for (int k = i + 1; k < lignes; k++) {
            double facteur = temp.donnees[k][i] / temp.donnees[i][i];
            for (int j = i; j < colonnes; j++) {
                temp.donnees[k][j] -= facteur * temp.donnees[i][j];
            }
        }
    }
    return det;
}

void Matrice::afficher() const {
    for ( int i = 0; i < lignes ; i++){
        std::cout<<"[";
        for ( int j = 0 ; j < colonnes ; j++){
            std::cout<<donnees[i][j]<<" ";
        }
        std::cout<<"]"<<std::endl;
    }
}

Matrice Matrice::transpose() const{
    Matrice resultat ( colonnes , lignes );
    for ( int i = 0; i < lignes ; i++){
        for (int j = 0 ; j < colonnes ; j ++){
            resultat.donnees[j][i]=donnees[i][j];
        }
    }
    return resultat;
}



Matrice Matrice::inverse() const {
    if (lignes != colonnes) {
        throw std::invalid_argument("Seules les matrices carrées peuvent être inversées");
    }
    
    double det = determinant();
    if (std::abs(det) < 1e-10) {
        throw std::runtime_error("La matrice n'est pas inversible (déterminant nul)");
    }
    
    // Création de la matrice augmentée [A|I]
    Matrice augmentee(lignes, 2 * colonnes);
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            augmentee.donnees[i][j] = donnees[i][j];
            augmentee.donnees[i][j + colonnes] = (i == j) ? 1.0 : 0.0;
        }
    }
    
    // Méthode de Gauss-Jordan
    for (int i = 0; i < lignes; i++) {
        // Recherche du pivot
        int pivot = i;
        for (int k = i + 1; k < lignes; k++) {
            if (std::abs(augmentee.donnees[k][i]) > std::abs(augmentee.donnees[pivot][i])) {
                pivot = k;
            }
        }
        
        if (pivot != i) {
            std::swap(augmentee.donnees[i], augmentee.donnees[pivot]);
        }
        
        // Normalisation de la ligne pivot
        double diviseur = augmentee.donnees[i][i];
        for (int j = 0; j < 2 * colonnes; j++) {
            augmentee.donnees[i][j] /= diviseur;
        }
        
        // Élimination
        for (int k = 0; k < lignes; k++) {
            if (k != i) {
                double facteur = augmentee.donnees[k][i];
                for (int j = 0; j < 2 * colonnes; j++) {
                    augmentee.donnees[k][j] -= facteur * augmentee.donnees[i][j];
                }
            }
        }
    }
    
    // Extraction de la partie inverse
    Matrice resultat(lignes, colonnes);
    for (int i = 0; i < lignes; i++) {
        for (int j = 0; j < colonnes; j++) {
            resultat.donnees[i][j] = augmentee.donnees[i][j + colonnes];
        }
    }
    
    return resultat;
}

double Matrice::valeurPropreMaxItere() const {
    if (!Carree()) {
        throw std::invalid_argument("La matrice doit être carrée pour calculer les valeurs propres.");
    }

    Matrice b_k(lignes, 1);

    // Initialisation avec un vecteur aléatoire
    for (int i = 0; i < lignes; i++) {
        b_k.donnees[i][0] = static_cast<double>(rand()) / RAND_MAX;
    }

    double valeurPropre = 0.0;
    for (int iter = 0; iter < 1000; iter++) {
        Matrice b_k1 = (*this) * b_k;
        double norme = 0.0;
        for (int i = 0; i < lignes; i++) {
            norme += b_k1.donnees[i][0] * b_k1.donnees[i][0];
        }
        norme = sqrt(norme);
        for (int i = 0; i < lignes; i++) {
            b_k.donnees[i][0] = b_k1.donnees[i][0] / norme;
        }
        Matrice Ab_k = (*this) * b_k;
        valeurPropre = 0.0;
        for (int i = 0; i < lignes; i++) {
            valeurPropre += b_k.donnees[i][0] * Ab_k.donnees[i][0];
        }
    }
    return valeurPropre;
}

double Matrice::valeurPropreMinItere() const {
    Matrice inverseMatrice = this->inverse();
    double valeurPropreMaxInverse = inverseMatrice.valeurPropreMaxItere();
    return 1.0 / valeurPropreMaxInverse;
}

Matrice Matrice::vecteurPropreAssocieItere(double valeurPropre) const {
    if (!Carree()) {
        throw std::invalid_argument("La matrice doit être carrée pour calculer les vecteurs propres.");
    }

    Matrice A_minus_lambdaI = *this;
    for (int i = 0; i < lignes; i++) {
        A_minus_lambdaI.donnees[i][i] -= valeurPropre;
    }

    Matrice b_k(lignes, 1);
    for (int i = 0; i < lignes; i++) {
        b_k.donnees[i][0] = static_cast<double>(rand()) / RAND_MAX;
    }

    for (int iter = 0; iter < 1000; iter++) {
        Matrice b_k1 = A_minus_lambdaI.inverse().operator*(b_k);
        double norme = 0.0;
        for (int i = 0; i < lignes; i++) {
            norme += b_k1.donnees[i][0] * b_k1.donnees[i][0];
        }
        norme = sqrt(norme);
        for (int i = 0; i < lignes; i++) {
            b_k.donnees[i][0] = b_k1.donnees[i][0] / norme;
        }
    }
    return b_k;
}

Matrice Matrice::puissance(int exposant) const {
    if (exposant < 0) {
        throw std::invalid_argument("L'exposant doit être un entier non négatif.");
    }
    if (!Carree()) {
        throw std::invalid_argument("La matrice doit être carrée pour l'élévation à une puissance.");
    }

    Matrice resultat(lignes, colonnes);
    // Initialisation à la matrice identité
    for (int i = 0; i < lignes; i++) {
        resultat.donnees[i][i] = 1.0;
    }

    Matrice base = *this;
    while (exposant > 0) {
        if (exposant % 2 == 1) {
            resultat = resultat.operator*(base);
        }
        base = base.operator*(base);
        exposant /= 2;
    }
    return resultat;
}

// Méthode du gradient à pas simple
// Résout le système Ax = b avec un pas fixe rho
Matrice Matrice::gradientPasSimple(const Matrice& b, const Matrice& x0, double rho, double tol, int maxIter) const {
    if (!Carree()) {
        throw std::invalid_argument("La matrice A doit être carrée.");
    }
    if (b.getLignes() != lignes || b.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur b doit avoir la même dimension que A et être un vecteur colonne.");
    }
    if (x0.getLignes() != lignes || x0.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur x0 doit avoir la même dimension que A et être un vecteur colonne.");
    }

    Matrice x = x0;  // Solution courante
    
    for (int iter = 0; iter < maxIter; iter++) {
        // Calcul du résidu : r = b - Ax
        Matrice r = b - (*this) * x;
        
        // Calcul de la norme du résidu pour le critère d'arrêt
        double norme_r = 0.0;
        for (int i = 0; i < r.getLignes(); i++) {
            norme_r += r(i, 0) * r(i, 0);
        }
        norme_r = sqrt(norme_r);
        
        // Test de convergence
        if (norme_r < tol) {
            std::cout << "Convergence atteinte en " << iter << " iterations (pas simple)" << std::endl;
            break;
        }
        
        // Mise à jour : x = x + rho * r
        x = x + r * rho;
    }
    
    return x;
}

// Méthode du gradient à pas optimal
// Résout le système Ax = b avec optimisation du pas à chaque itération
Matrice Matrice::gradientPasOptimal(const Matrice& b, const Matrice& x0, double tol, int maxIter) const {
    if (!Carree()) {
        throw std::invalid_argument("La matrice A doit être carrée.");
    }
    if (b.getLignes() != lignes || b.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur b doit avoir la même dimension que A et être un vecteur colonne.");
    }
    if (x0.getLignes() != lignes || x0.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur x0 doit avoir la même dimension que A et être un vecteur colonne.");
    }

    Matrice x = x0;  // Solution courante
    
    for (int iter = 0; iter < maxIter; iter++) {
        // Calcul du résidu : r = b - Ax
        Matrice r = b - (*this) * x;
        
        // Calcul de la norme du résidu pour le critère d'arrêt
        double norme_r = 0.0;
        for (int i = 0; i < r.getLignes(); i++) {
            norme_r += r(i, 0) * r(i, 0);
        }
        norme_r = sqrt(norme_r);
        
        // Test de convergence
        if (norme_r < tol) {
            std::cout << "Convergence atteinte en " << iter << " iterations (pas optimal)" << std::endl;
            break;
        }
        
        // Calcul du pas optimal : rho = (r^T * r) / (r^T * A * r)
        Matrice Ar = (*this) * r;
        
        double r_dot_r = 0.0;      // r^T * r
        double r_dot_Ar = 0.0;     // r^T * A * r
        
        for (int i = 0; i < r.getLignes(); i++) {
            r_dot_r += r(i, 0) * r(i, 0);
            r_dot_Ar += r(i, 0) * Ar(i, 0);
        }
        
        if (std::abs(r_dot_Ar) < 1e-15) {
            std::cerr << "Division par zéro dans le calcul du pas optimal" << std::endl;
            break;
        }
        
        double rho = r_dot_r / r_dot_Ar;
        
        // Mise à jour : x = x + rho * r
        x = x + r * rho;
    }
    
    return x;
}

Matrice Matrice::gradientConjugue(const Matrice& b, const Matrice& x0, double tol, int maxIter) const {
    if (!Carree()) { 
        throw std::invalid_argument("La matrice A doit être carrée.");
    }
    if (b.getLignes() != lignes || b.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur b doit avoir la même dimension que A et être un vecteur colonne.");
    }
    if (x0.getLignes() != lignes || x0.getColonnes() != 1) {
        throw std::invalid_argument("Le vecteur x0 doit avoir la même dimension que A et être un vecteur colonne.");
    }

    Matrice x = x0;  // Solution courante
    Matrice r = b - (*this) * x;  // Résidu initial
    Matrice p = r;   // Direction de recherche initiale
    
    // Calcul de r^T * r initial
    double rsold = 0.0;
    
    for (int i = 0; i < r.getLignes(); i++){
        rsold += r(i, 0) * r(i, 0);
    }


    for (int iter = 0; iter < maxIter; iter++){
        // Test de convergence
        if (sqrt(rsold) < tol) {
            std::cout << "Convergence atteinte en " << iter << " iterations (gradient conjugue)" << std::endl;
            break;
        }
        
        // Calcul de A * p
        Matrice Ap = (*this) * p;
        
        // Calcul du pas optimal : alpha = (r^T * r) / (p^T * A * p)
        double pAp = 0.0;

        for (int i = 0; i < p.getLignes(); i++){
            pAp += p(i, 0) * Ap(i, 0);
        }
        
        if (std::abs(pAp) < 1e-15) {
            break;
        }
        
        double alpha = rsold / pAp;

        // Mise à jour de la solution et du résidu
        for (int i = 0; i < x.getLignes(); i++) {
            x(i, 0) += alpha * p(i, 0);
            r(i, 0) -= alpha * Ap(i, 0);
        }

        double rsnew = 0.0;
        for (int i = 0; i < r.getLignes(); i++) {
            rsnew += r(i, 0) * r(i, 0);
        }

        // Calcul du coefficient beta
        double beta = rsnew / rsold;
        
        for (int i = 0; i < p.getLignes(); i++) {
            p(i, 0) = r(i, 0) + beta * p(i, 0);
        }

        rsold = rsnew;
    }

    return x;
}

// Norme du max pour un vecteur colonne : ||v||_∞ = max_i |v_i|
double Matrice::normeMax(const Matrice& v) {
    if (v.getColonnes() != 1) {
        throw std::invalid_argument("normeMax ne s'applique qu'aux vecteurs colonnes");
    }
    
    double max_val = std::abs(v(0, 0));
    for (int i = 1; i < v.getLignes(); i++) {
        double abs_val = std::abs(v(i, 0));
        if (abs_val > max_val) {
            max_val = abs_val;
        }
    }
    return max_val;
}

// Calcul de l'erreur en norme du max entre solution exacte et approchée
// Erreur = ||u_exact - u_approx||_∞ = max_i |u_exact[i] - u_approx[i]|
double Matrice::erreurNormeMax(const Matrice& u_exact, const Matrice& u_approx) {
    if (u_exact.getLignes() != u_approx.getLignes() || 
        u_exact.getColonnes() != u_approx.getColonnes()) {
        throw std::invalid_argument("Les matrices doivent avoir les mêmes dimensions");
    }
    if (u_exact.getColonnes() != 1) {
        throw std::invalid_argument("erreurNormeMax ne s'applique qu'aux vecteurs colonnes");
    }
    
    Matrice diff = u_exact - u_approx;
    return normeMax(diff);
}

// Écriture dans un fichier
void Matrice::writingfile(const std::string& filename) const {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Erreur lors de l'ouverture du fichier " << filename << std::endl;
        return;
    }
    for (int i = 0; i < lignes; ++i) {
        for (int j = 0; j < colonnes; ++j) {
            file << donnees[i][j];
            if (j < colonnes - 1) file << "\t";
        }
        file << std::endl;
    }
    file.close();
}

