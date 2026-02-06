#include <iostream>
#include <vector>
#include <cmath>
#include <chrono>
#include <fstream>
#include "matrice_tridiagonale.hpp"
#include "matrice.hpp"
#include "tests.hpp"

void question1et2() {
    std::cout << "Question 1: Les Methodes du gradient" << std::endl;
    std::cout <<std::endl<< "Les 3 methodes sont ecrite dans matrice_tridiagonale.cpp :" << std::endl;
    std::cout << "gradientPasSimple() - pas fixe rho" << std::endl;
    std::cout << "gradientPasOptimal() - pas optimal a chaque iteration" << std::endl;
    std::cout << "gradientConjugue() - directions conjuguees" << std::endl;

    std::cout<<" A noter que j'ai aussi ces fonction dans mon Fichier matrice.cpp pour des matrices Complete"<<std::endl;
    std::cout<<std::endl<< "petit test rapide avec n=100 :" << std::endl;
    
    int n = 100;
    double h = 1.0/(n+1), mu = 0.3, alpha = 0.5;
    MatriceTridiagonale M(n, h, mu, alpha);
    std::vector<double> b(n, 1.0), x0(n, 0.0);

    auto t1 = std::chrono::high_resolution_clock::now(); //std::chrono::high_resolution permet de mesurer le temps écoulé
    M.gradientPasSimple(b, x0, 0.0001, 1e-6, 5000);
    auto t2 = std::chrono::high_resolution_clock::now();
    std::cout << "  Le gradiant à pas simple   : "<< std::chrono::duration_cast<std::chrono::milliseconds>(t2-t1).count()<< " ms" << std::endl;
    
    t1 = std::chrono::high_resolution_clock::now();
    M.gradientPasOptimal(b, x0, 1e-6, 5000);
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "  Gradiant à pas optimal  : "<< std::chrono::duration_cast<std::chrono::milliseconds>(t2-t1).count()<< " ms" << std::endl;
    
    t1 = std::chrono::high_resolution_clock::now();
    M.gradientConjugue(b, x0, 1e-6, 5000);
    t2 = std::chrono::high_resolution_clock::now();
    std::cout << "  gradiant conjugue : "<< std::chrono::duration_cast<std::chrono::milliseconds>(t2-t1).count()<< " ms" << std::endl;

    std::cout<<"on retrouve la fonction pour le calcul de l'erreur dans tests.cpp qui s'appelle erreurNormeMax()"<<std::endl;
}


void question3() {

    std::cout << "Question 3: Equation de chaleur et Convergence" << std::endl;
    
    int n = 99;
    double L = 1.0; 
    double h = L / (n + 1);
    double mu = 0.3;  // Fixer
    double T = 0.4; 
    
    std::cout << "n = " << n << std::endl;
    std::cout<< " h = " << h <<std::endl;
    std::cout << " mu = " << mu << std::endl;
    std::cout << "avec comme condition initiale : u(0,x) = exp(-4096(x-1/2)^2)" << std::endl << std::endl;
    std::vector<double> u0 = conditionInitiale(n, h);

    std::vector<double> alphas = {0.25, 0.5, 0.75, 1.0,1.5,2.0};
    
    std::cout << "Test de l'équation de la chaleur Itérative et Convergence vers solution exacte :" << std::endl;
    for(double alpha : alphas) {
        MatriceTridiagonale A(n, h, mu, alpha);
        int nb_pas;
        std::vector<double> u_num = A.EquationChaleurItérative(u0, T, nb_pas);
        std::vector<double> u_exact = solutionExacte(n, h, mu, T);
        double erreur = MatriceTridiagonale::erreurNormeMax(u_exact, u_num);
        std::cout << "alpha=" << alpha << " : " << nb_pas << " pas  erreur de :" << erreur << std::endl;
        std::string filename = "resultats/Equation_chaleur_iterative_alpha_" + std::to_string(alpha).substr(0,4) + ".dat";
        A.exporterSolution(u_num, filename);
    }
    
    std::cout << "Test de l'équation de la Chaleur 1D :" << std::endl;
    for(double alpha : alphas) {
        MatriceTridiagonale A(n, h, mu, alpha);
        int nb_pas;
        std::vector<double> u_num = A.EquationChaleur1D(u0, T, nb_pas);
        std::vector<double> u_exact = solutionExacte(n, h, mu, T);
        double erreur = MatriceTridiagonale::erreurNormeMax(u_exact, u_num);
        std::cout << "alpha=" << alpha << " : " << nb_pas << " pas  erreur de :" << erreur << std::endl;

        std::string filename = "resultats/Equation_chaleur_1D_alpha_" + std::to_string(alpha).substr(0,4) + ".dat";
        A.exporterSolution(u_num, filename);
    }
    
    MatriceTridiagonale A(n, h, mu, 1.0);
    A.exporterSolution(u0, "resultats/condition_initiale.dat"); 
    A.exporterEvolutionTemporelle(u0, T, "resultats/evolution_Ité.dat", true);
    
    MatriceTridiagonale A_imp(n, h, mu, 2.0);
    A_imp.exporterEvolutionTemporelle(u0, T, "resultats/evolution1D.dat", false);
    
    std::cout << "Les solutions numeriques convergent vers la solution exacte" << std::endl;
    std::cout << " L'erreur diminue quand alpha diminue car plus de pas de temps pour une meilleur précisions" << std::endl;
    std::cout<< "On remarque également des nan pour les alpha supérieur a 1 donc on va cantonner pour la suite a alpha <=1 "<<std::endl;
    std::cout << "les données des graphique sont généré aussi dans le fichier resultats." << std::endl;
    std::cout <<" Pour la visualisation il suffit de faire : make plot_q3" << std::endl;
    std::cout<<" sur les graphique on remarque la courbe de la solution exact et les deux méthode converge vers cette celle ci "<<std::endl;
}

void question4() {
    std::cout << "Q4 : Visualisation des convergence pour différents alpha " << std::endl;
    std::cout << "les fonction sont dans matrice_tridiagonale.cpp" << std::endl;
    std::cout<<"Elles s'appellent ; exporterSolution et exporterEvolutionTemporelle "<<std::endl;
    std::cout << "les fichiers sont crée dans resultats/ ; pour un affichage il suffit de faire :make plot_q3" << std::endl;
    std::cout<<"et d'ouvrir le png comparaison_ité_sol "<<std::endl;

    int n = 50;
    double h = 1.0/(n+1), mu = 0.3, T = 0.1;
    MatriceTridiagonale A(n, h, mu, 1.0);
    
    std::vector<double> u0 = conditionInitiale(n, h);

    A.exporterSolution(u0, "resultats/test_export.dat");
    A.exporterEvolutionTemporelle(u0, T, "resultats/test_evolution.dat", true);

    std::cout<<std::endl<<"On remarque que les données converge mieux pour les petit alpha, même si c'est peux precis en vue graphique"<<std::endl;
    std::cout<<"dans les fichier de donée on peux le lire plus facilement que les valeur diminue avec alpha petit "<<std::endl;
    std::cout<<"export et évolution sont les nom de fichier de donnée crée"<<std::endl; 
}

void question6_graph() {
    
    const double mu = 0.3;
    const double alpha = 0.5;
    const double T = 0.1;
    const std::vector<int> tailles = {32, 64, 128, 256, 512, 1024}; // Pas besoin de faire plus pour mon PC perso

    for (int n : tailles) {
        double h = 1.0 / (n + 1);
        MatriceTridiagonale M(n, h, mu, alpha);
        std::vector<double> u0 = conditionInitiale(n, h);

        int nb_pas;
        std::vector<double> u = M.EquationChaleur1D(u0, T, nb_pas);

        std::string filename = "resultats/solution_n" + std::to_string(n) + ".dat";
        M.exporterSolution(u, filename);
    }
}

void exporterSolutionMatriceComplete(const std::vector<double>& u, double h, const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "fichier non trouvé " << filename << std::endl;
        return;
    }

    file << "x"<<"\t"<<"u(x)"<<"\n";
    file << "0.0"<<"\t"<<"0.0"<<"\n";
    const int n = u.size();
    for (int i = 0; i < n; ++i) {
        const double x = (i + 1) * h;
        file << x << "\t" << u[i] << "\n";
    }
    file << "1.0"<<"\t"<<"0.0"<<"\n";
}

void question6_graph_matrice_complete() {

    const double mu = 0.3;
    const double alpha = 0.5;
    const double T = 0.1;
    // Limite volontaire côté dense : la matrice pleine explose vite en mémoire/temps.
    // Ajuste si ton PC tient plus.
    const std::vector<int> tailles = {32, 64, 128, 256}; // Je ne pouvez pas faire plus et je voudrai éviter le crash de PC

    for (int n : tailles) {

        double h = 1.0 / (n + 1);
        double dt_theorique = alpha * h * h / (2.0 * mu);
        double dt = dt_theorique * (2.0 / alpha);
        int nb_pas = std::ceil(T / dt);
        dt = T / nb_pas;
        double coeff = dt * mu / (h * h);

        // Construction de la matrice A dense
        Matrice A(n, n);
        for (int i = 0; i < n; ++i) {
            // Diagonale principale
            A(i, i) = 1.0 + 2.0 * coeff;
            if (i > 0) A(i, i - 1) = -coeff;
            if (i + 1 < n) A(i, i + 1) = -coeff;
        }

        std::vector<double> u0v = conditionInitiale(n, h);

        // Conversion en Matrice
        Matrice u(n, 1);
        for (int i = 0; i < n; ++i) {
            u(i, 0) = u0v[i];
        }

        const double tol_gc = 1e-10;
        // on limite pour pas tout casser
        const int maxIter_gc = std::max(500, 5 * n);

        // u_{k+1} en partant de l'itéré précédent comme guess
        Matrice x = u;
        for (int k = 0; k < nb_pas; ++k) {
            x = A.gradientConjugue(u, x, tol_gc, maxIter_gc);
            u = x;
        }

        std::vector<double> u_final(n);
        for (int i = 0; i < n; ++i) u_final[i] = u(i, 0);

        std::string filename = "resultats/solution_dense_n" + std::to_string(n) + ".dat";
        exporterSolutionMatriceComplete(u_final, h, filename);
    }
}







int main() {
    std::cout<<std::endl<<" Petit affichage de selection pour les question pour une meilleur lisibilité "<<std::endl;
    std::cout<<std::endl <<"1 Questions 1-2 : Methodes du gradient + Erreur" << std::endl;
    std::cout << "3 la question 3 Equation de chaleur 1D" << std::endl;
    std::cout << "4 la question 4 : Export et la visualisation" << std::endl;
    std::cout << "5 la question 5 : comparaison" << std::endl;
    std::cout << "6 la question 6 : Stabilité" << std::endl;
    std::cout << "7 la question 7 : Précision" << std::endl;
    std::cout << "8 pour tout lancer ( moins lisible )" << std::endl;
    std::cout << "9 pour généré les données de la question 6 pour seulement la tridiagonale" << std::endl;
    std::cout << "10 pour générer les données de la question 6 pour tridiagonale + matrice complète" << std::endl;
    
    int choix;
    std::cin >> choix;
    
    system("mkdir -p resultats");

    switch(choix) {
        case 1: question1et2(); break;
        case 3: question3(); break;
        case 4: question4(); break;
        case 5: test_comparaison(); break;
        case 6: test_stabilité(); break;
        case 7: test_precision(); break;
        case 8:
            question1et2();
            question3();
            question4();
            test_comparaison();
            test_stabilité();
            test_precision();
            break;
        case 9:
            question6_graph();
            break;
        case 10:
            question6_graph();
            question6_graph_matrice_complete();
            break;
        default:
            std::cout << "Chiffre saisie érronée" << std::endl;
    }    
    return 0;
}
