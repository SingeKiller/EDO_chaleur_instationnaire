#pragma once

#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <cmath>

class Matrice {

    private:
        std::vector<std::vector<double>> donnees;
        int lignes;
        int colonnes;
    
    public:
        // Constructeurs
        Matrice();
        Matrice(int ligne, int colonne);
        
        // Opérateurs arithmétiques
        Matrice operator+(const Matrice& autre) const;
        Matrice operator-(const Matrice& autre) const;
        Matrice operator*(const Matrice& autre) const;
        Matrice operator*(double scalaire) const;  
        Matrice operator/(double scalaire) const;  
        double& operator()(int i, int j);
        const double& operator()(int i, int j) const;

        //test
        bool Symetrique() const; // Vérifie si la matrice est symétrique
        bool Identite() const; 
        bool Carree() const; //Vérifie si la matrice est carrée
        bool Nulle() const; 
        bool Diagonale() const; 
        bool TriangulaireSup() const;
        bool TriangulaireInf() const;
        bool PositiveDefinie() const; // Vérifie si la matrice est définie positive

        double determinant() const; // Calcul du déterminant methode pivot de gauss
        Matrice transpose() const;  // Transposition de la matrice 
        Matrice inverse() const;   // Inversion de la matrice par la méthode de Gauss
        double valeurPropreMaxItere() const; // Méthode de la puissance pour la plus grande valeur propre
        double valeurPropreMinItere() const; // Méthode de la puissance inverse pour la plus petite valeur propre
        Matrice vecteurPropreAssocieItere(double valeurPropre) const; 
        Matrice puissance(int exposant) const; // Élévation de la matrice à une puissance entière   
        
        // Méthodes de résolution de systèmes linéaires
        Matrice gradientPasSimple(const Matrice& b, const Matrice& x0, double rho, double tol=1e-10, int maxIter=1000) const;
        Matrice gradientPasOptimal(const Matrice& b, const Matrice& x0, double tol=1e-10, int maxIter=1000) const;
        Matrice gradientConjugue(const Matrice& b, const Matrice& x0, double tol=1e-10, int maxIter=1000) const;

        // Fonctions utilitaires pour vecteurs colonnes
        static double normeMax(const Matrice& v);  // Norme infinie d'un vecteur colonne
        static double erreurNormeMax(const Matrice& u_exact, const Matrice& u_approx);  // Erreur en norme max

        //sortie 
        void afficher() const;       
        void writingfile(const std::string& filename) const;  
        int getLignes() const { return lignes; }
        int getColonnes() const { return colonnes; }
};