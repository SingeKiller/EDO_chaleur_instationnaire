#include <iostream>
#include <vector>
#include <cmath>
#include <chrono>
#include "tests.hpp"
#include "matrice_tridiagonale.hpp"
#include "matrice.hpp"

std::vector<double> conditionInitiale(int n, double h) {
    std::vector<double> u0(n);
    for(int i = 0; i < n; i++) {
        double x = (i+1)*h;
        u0[i] = std::exp(-4096.0*(x-0.5)*(x-0.5));
    }
    return u0;
}

//fontion pour la solution exacte pour raccourcir le code
auto G(double x, double coef, double denominateur) { 
    const double z = x - 0.5;
    return coef * std::exp(-4096.0 * z * z / denominateur);
};

std::vector<double> solutionExacte(int n, double h, double mu, double T) {
    std::vector<double> u(n, 0.0);

    const double denominateur = 1.0 + 16384.0 * mu * T;
    const double coef = 1.0 / std::sqrt(denominateur);
    const int M = 10; // Nombre de termes dans la sommes 

    for (int i = 0; i < n; ++i) {
        // position x
        const double x = (i + 1) * h;
        double s = 0.0;
        // Somme sur m de -M à M
        for (int m = -M; m <= M; ++m) {
            // décalage pour les conditions aux limites
            const double shift = 2.0 * m;
            // ici on calcule la somme
            s += G(x + shift, coef, denominateur) - G(-x + shift, coef, denominateur);
        }
        u[i] = s;
    }

    return u;
}

void test_stabilité() {
    std::cout << "Question 6 : la stabilité en mémoire ou en temps" << std::endl << std::endl;
    
    double mu = 0.3;
    double alpha = 0.5;
    std::cout << "Test stockage Classique (O(n²)) :" << std::endl;
    std::cout<<" dans le cas normal on stock n*n valeurs de type double , hors une valeur c'est 8 octets "<< std::endl;
    std::cout<<"donc pour le calcule on va se baser sur la formule suivant n*n*8/10⁶ pour l'avoir en Mo car 1 Mo c'est 10⁶" << std::endl;

    for(int n = 100; n <= 2000; n += 500) {
        try {
            Matrice M(n, n);  // constructeur classique
            std::cout << "donc pour  n = " << n << " la mémoire est de : " << n*n*8/1e6 << " Mo)" << std::endl;
        } 
        catch(...) {
            std::cout << "  n = " << n << " : ECHEC" << std::endl;
            break;
        }
    }
    std::cout<<std::endl<< "donc imaginons avec simplement n = 100000 on a " << (unsigned long)100000*100000*8/1e6 << " Mo c'est énorme pour simplement une Matrice" << std::endl;
    std::cout<<std::endl <<"Test stockage tridiagonal (O(7)) :" << std::endl;
    std::cout<<"même principe ici on stock 7 donnée dans notre class donc O(7)*8 ceux qui donne 56octets" << std::endl;

    for(int n = 1000; n <= 100000; n += 10000) {
        try {
            double h = 1.0/(n+1);
            MatriceTridiagonale M(n, h, mu, alpha);
            std::vector<double> b(n, 1.0);
            std::vector<double> x0(n, 0.0);
            M.gradientConjugue(b, x0, 1e-6, 100);  // peu d'itérations
            
            std::cout << " donc pour n = " << n << " on reste a 56 octets " << std::endl;
        } 
        catch(...) {
            std::cout << " donc pour n = " << n << " on a Erreur" << std::endl;
            break;
        }
    }
    
    std::cout <<std::endl<< " on obtient un gain de mémoire de facteur : " << (2000*2000*8)/56 << std::endl;
    std::cout << "Donc une stabilité de temps de calcule et de mémoire" << std::endl;
    std::cout << "Ainsi pour répondre a la question la mémoire est limitante et va demander donc plus ded temps de calcule sur le long terme" << std::endl;
}


void test_precision() {
    std::cout << "question 7:pour le meilleur (alpha, N) pour une erreur inférieure a 10⁻5 " << std::endl;

    // on marque les paramètre
    double mu = 0.3;
    double T = 0.1;
    const double seuil = 1e-5;
    double meilleur_erreur = 1e300;
    double meilleur_alpha = 0.0;
    int meilleur_n = 0;
    bool trouve = false;
    
    for(double alpha = 0.05; alpha <= 1.0; alpha += 0.05) {
        for(int n = 50; n <= 300; n += 50) {
            double h = 1.0/(n+1);
            MatriceTridiagonale M(n, h, mu, alpha);
            std::vector<double> u0 = conditionInitiale(n, h);
            std::vector<double> u_exact = solutionExacte(n, h, mu, T);
            int nb_pas;
            //Pour la question "stabilité" alpha<=1, on utilise l'explicite

            std::vector<double> u_num = M.EquationChaleurItérative(u0, T, nb_pas);
            double erreur = MatriceTridiagonale::erreurNormeMax(u_exact, u_num);

            const bool ok = (erreur <= seuil);
            if (ok) {

                // On cherche le meilleur couple (alpha, N)
                if (!trouve or n < meilleur_n or (n == meilleur_n && alpha > meilleur_alpha) or (n == meilleur_n and alpha == meilleur_alpha and erreur < meilleur_erreur)) {
                    trouve = true;
                    meilleur_erreur = erreur;
                    meilleur_alpha = alpha;
                    meilleur_n = n;
                }
            }
            
            std::cout << "pour alpha = " << alpha << ", n = " << n << " l'erreur est de = " << erreur;
            if(erreur < seuil) {
                std::cout << " on a un résultat";
            }
            std::cout << std::endl;
        }
    }

    if (trouve) {
        std::cout << std::endl<< "un des meilleur couple (alpha, N) pour obtenir une erreur <= 1e-5 : ("<< meilleur_alpha << ", " << meilleur_n << ")"<< " avec erreur = " << meilleur_erreur << std::endl;
    } 
    else {
        std::cout << std::endl<< "Aucun couple (alpha, N) n'atteint le seuil 1e-5."<< " Il faut augmenter N et/ou adapter alpha." << std::endl;
    }
    std::cout<<std::endl<<"Ainsi tous résultat ou il y a (on a un résultat) signifie que l'erreur est inférieur a 10⁻5" <<std::endl;
}


void test_comparaison() {
    std::cout << "Question 5 : Performance des méthode de gradient" << std::endl << std::endl;
    
    double mu = 0.3;
    double alpha = 0.5;
    int i=0;
    std::cout << "Test avec mu = " << mu << std::endl<<"alpha = " << alpha << std::endl << std::endl;
    
    for(int n = 32; n <= 1000; n *= 2) {
        double h = 1.0/(n+1);
        MatriceTridiagonale M(n, h, mu, alpha);
        
        // Condition initiale simple
        std::vector<double> b(n, 1.0);  
        std::vector<double> x0(n, 0.0);
        
        std::cout << "pour n = " << n << " :" << std::endl;
        
        // Gradient a pas simple
        auto t1 = std::chrono::high_resolution_clock::now(); // debut du chrono
        std::vector<double> sol1 = M.gradientPasSimple(b, x0, 0.0001, 1e-6, 5000);
        auto t2 = std::chrono::high_resolution_clock::now(); // fin du chrono

        auto duree1 = std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t1).count(); // duree en ms
        std::cout << "pour i = " << i << " le gradiant a Pas simple : " << duree1 << " ms" << std::endl;

        // Gradient a pas optimal  
        t1 = std::chrono::high_resolution_clock::now();
        std::vector<double> sol2 = M.gradientPasOptimal(b, x0, 1e-6, 5000);
        t2 = std::chrono::high_resolution_clock::now();

        auto duree2 = std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t1).count();
        std::cout << "pour i = " << i << " le gradiant a Pas optimal : " << duree2 << " ms" << std::endl;
        
        // Gradient conjugue
        t1 = std::chrono::high_resolution_clock::now();
        std::vector<double> sol3 = M.gradientConjugue(b, x0, 1e-6, 5000);
        t2 = std::chrono::high_resolution_clock::now();

        auto duree3 = std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t1).count();
        std::cout << "pour i = " << i << " le gradiant a Conjugue : " << duree3 << " ms" << std::endl;
        i = i + 1;
    }
    
    std::cout<<std::endl << "on remarque que le gradient conjugue est le plus rapide de loin" << std::endl;
    std::cout<<"De plus on remarque que les de premier Gradiant croits d'un multiplicateur *2 en terme de temps donc on a une limitation rapidement avec la taille de la matrice" << std::endl;
    std::cout<<"je me suis amusez a tester des Valeur aberrante j'en ai fait surchauffer mon processeur avec i = 100 " << std::endl;
    std::cout<<"PS : A NE PAS REFAIRE "<<std::endl<<std::endl;
}
