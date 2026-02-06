#include <SFML/Graphics.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include "matrice_tridiagonale.hpp"
#include "fonction.hpp"



int main() {
    sf::RenderWindow window(sf::VideoMode(1600, 980), "Teste de l'équation de Chaleur 1D Visualisation graphique intéractive", sf::Style::Close);
    window.setFramerateLimit(60);
    sf::Font font;

    // Chargement de la police
    if (!font.loadFromFile("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf")) {
        if (!font.loadFromFile("/usr/share/fonts/TTF/DejaVuSans.ttf")) {
            font.loadFromFile("arial.ttf");
        }
    }

    // État de la simulation
    bool running = false;
    double currentTime = 0.0;

    // Paramètres modifiables
    Param mu{"Mu", 0.3, 0.05, 0.01, 1.0};
    Param alpha{"Alpha ", 0.5, 0.05, 0.05, 1.0};
    Param duration{"Intervalle", 0.5, 0.1, 0.1, 2.0};
    Param nParam{"Taille de la matrice", 99, 20, 19, 499};
    Param kInit{"Valeur Initiale", 4096, 256, 256, 16384};

    // Données de la simulation
    std::vector<double> u;
    std::vector<double> u0;
    std::vector<sf::Vector2f> curve;
    std::vector<sf::Vector2f> curveAnalytique;
    float minY = -0.1, maxY = 1.1;
    double h = 0.0;
    int n = nParam.valeur;
    double kReference = kInit.valeur;  // Valeur de k utilisée pour la condition initiale

    // Initialisation
    resetSimulation(n, h, nParam, kInit, u0, u, curve, minY, maxY, currentTime);
    
    // Initialiser la solution analytique
    std::vector<double> u_exact = solutionAnalytique(n, h, currentTime, mu.valeur, kReference);
    curveAnalytique = makeProfileCurve(u_exact, h);
    
    // calcul minY/maxY pour les deux courbes
    float minY2, maxY2;
    computeMinMaxY(curveAnalytique, minY2, maxY2);
    minY = std::min(minY, minY2);
    maxY = std::max(maxY, maxY2);

    // Disposition de l'interface
    const float padding = 20.; // espacement
    const float leftPanelW = 400.; // largeur du panneau de gauche

    // elements de l'interface
    Button Start;
    Button Stop;
    Button Reset;
    std::vector<ParamRow> rows(5);
    rows[0].param = &mu;
    rows[1].param = &alpha;
    rows[2].param = &duration;
    rows[3].param = &nParam;

    // Boucle est ouverture de la fenêtre
    while (window.isOpen()) {
        sf::Event e;

        while (window.pollEvent(e)) {

            if (e.type == sf::Event::Closed) {
                window.close();
            }

            // Gestion des clics de souris ( les evenements )
            if (e.type == sf::Event::MouseButtonPressed and e.mouseButton.button == sf::Mouse::Left) {
                sf::Vector2f mp = window.mapPixelToCoords({e.mouseButton.x, e.mouseButton.y});
    
                if (clickButton(Start, mp)) {
                    running = true;
                } else if (clickButton(Stop, mp)) {
                    running = false;
                } else if (clickButton(Reset, mp)) {
                    running = false;
                    kReference = kInit.valeur;
                    resetSimulation(n, h, nParam, kInit, u0, u, curve, minY, maxY, currentTime);
                    std::vector<double> u_exact = solutionAnalytique(n, h, currentTime, mu.valeur, kReference);
                    curveAnalytique = makeProfileCurve(u_exact, h);
                    float minY2, maxY2;
                    computeMinMaxY(curveAnalytique, minY2, maxY2);
                    minY = std::min(minY, minY2);
                    maxY = std::max(maxY, maxY2);
                } else {

                    // Pour les boutons + / -
                    for (auto& r : rows) {
                        if (!r.param){
                            continue;
                        }
                        if (clickButton(r.moins, mp)) {
                            r.param->valeur = std::max(r.param->minV, r.param->valeur - r.param->step);
                            if (!running) {
                                kReference = kInit.valeur;
                                resetSimulation(n, h, nParam, kInit, u0, u, curve, minY, maxY, currentTime);
                                std::vector<double> u_exact = solutionAnalytique(n, h, currentTime, mu.valeur, kReference);
                                curveAnalytique = makeProfileCurve(u_exact, h);
                                float minY2, maxY2;
                                computeMinMaxY(curveAnalytique, minY2, maxY2);
                                minY = std::min(minY, minY2);
                                maxY = std::max(maxY, maxY2);
                            }
                            break;
                        }
                        if (clickButton(r.plus, mp)) {
                            r.param->valeur = std::min(r.param->maxV, r.param->valeur + r.param->step);
                            if (!running) {
                                kReference = kInit.valeur;
                                resetSimulation(n, h, nParam, kInit, u0, u, curve, minY, maxY, currentTime);
                                std::vector<double> u_exact = solutionAnalytique(n, h, currentTime, mu.valeur, kReference);
                                curveAnalytique = makeProfileCurve(u_exact, h);
                                float minY2, maxY2;
                                computeMinMaxY(curveAnalytique, minY2, maxY2);
                                minY = std::min(minY, minY2);
                                maxY = std::max(maxY, maxY2);
                            }
                            break;
                        }
                    }
                }
            }
        }


        // etape de simulation
        if (running and currentTime < duration.valeur) {

            double muV = std::max( (double) mu.valeur, 0.01);
            double alphaV = std::max(std::min((double)alpha.valeur, 1.0), 0.05);
            double T_target = std::min(currentTime + 0.01, (double)duration.valeur);
            int nb_pas;

            // on utilise la classe de la matrice tridiagonale
            double dt = alphaV * h * h / (2.0 * muV);
            MatriceTridiagonale M(n, h, muV, alphaV);
            u = M.EquationChaleur1D(u, T_target - currentTime, nb_pas);

            currentTime = T_target;

            if (currentTime >= duration.valeur) {
                running = false;
                currentTime = duration.valeur;
            }

            curve = makeProfileCurve(u, h);
            
            // Calculer la solution analytique
            std::vector<double> u_exact = solutionAnalytique(n, h, currentTime, muV, kReference);
            curveAnalytique = makeProfileCurve(u_exact, h);
            
        }

        // la Disposition des éléments de l'interface

        auto ws = window.getSize();
        sf::FloatRect leftPanel{0., 0., leftPanelW, (float)(ws.y)};
        sf::FloatRect plotArea{leftPanelW, 0., (float)(ws.x) - leftPanelW, (float)(ws.y)};

        // PLace des boutons dans la fenêtre
        float btnH = 42.;
        float btnW = (leftPanelW - padding * 2.);
        float y = padding;

        Start = Button{{padding, y, btnW, btnH}, running ? "Lancer (en cours)" : "Lancer"};
        y += btnH + 10;
        Stop = Button{{padding, y, btnW, btnH}, "Stop"};
        y += btnH + 10;
        Reset = Button{{padding, y, btnW, btnH}, "Reset"};
        y += btnH + 18;

        // Lignes des paramètres
        float rowH = 46.;
        float moinsW = 44.;
        float plusW = 44.;
        float valueW = 110.;

        for (size_t i = 0; i < rows.size(); ++i) {
            auto& r = rows[i];
            float rowTop = y + i * (rowH + 10.);
            float rowLeft = padding;
            float nameW = btnW - (moinsW + plusW + valueW + 16.);

            // Positionnement des éléments de la ligne
            r.moins = Button{{rowLeft +  nameW + 8., rowTop, moinsW, rowH}, "-"};
            r.valueBox = sf::FloatRect{rowLeft + nameW + 8. + moinsW + 8., rowTop, valueW, rowH};
            r.plus = Button{{rowLeft + nameW +  8. + moinsW + 8. + valueW + 8., rowTop, plusW, rowH}, "+"};
        }

        // Surbrillance des boutons au survol ( Hover Même principe que en CSS)
        sf::Vector2f mp = window.mapPixelToCoords(sf::Mouse::getPosition(window));
        
        setHover(Start, mp);
        setHover(Stop, mp);
        setHover(Reset, mp);
        for (auto& r : rows) {
            setHover(r.moins, mp);
            setHover(r.plus, mp);
        }

        // le Rendu final
        window.clear(bg());

        // Console de Gauche 

        drawRect(window, leftPanel, leftPanelBg(), stroke());
        drawButton(window, font, Start);
        drawButton(window, font, Stop);
        drawButton(window, font, Reset);

        // Parametres d'affichage

        if (!font.getInfo().family.empty()) {
            float headerY = padding + (42. + 10.) * 3. + 6.;
            drawText(window, font, "Parametres", {padding, headerY}, 18, textCol());
        }

        for (auto& r : rows) {
            if (!r.param){
            continue;
            }

            if (!font.getInfo().family.empty()) {
                drawText(window, font, r.param->Nom, {padding, r.moins.bounds.top + 12.}, 15, textCol());
            }

            drawButton(window, font, r.moins);
            drawButton(window, font, r.plus);
            drawRect(window, r.valueBox, valueBoxBg(), stroke());

            if (!font.getInfo().family.empty()) {
                char buf[64];
                if (r.param->Nom == "Taille (n)" or r.param->Nom == "Conditions Initiales") {
                    std::snprintf(buf, sizeof(buf), "%d", r.param->valeur);
                } 
                else{
                    std::snprintf(buf, sizeof(buf), "%.2f", r.param->valeur);
                }
                drawText(window, font, buf, {r.valueBox.left + 10., r.valueBox.top + 12.}, 15, textCol());
            }
        }

        // le graphique de la solution
        drawRect(window, plotArea, plotAreaBg(), stroke());
        sf::FloatRect plot = plotArea;
        plot.left += 24.;
        plot.top += 24.;
        plot.width -= 48.;
        plot.height -= 60.;
        drawRect(window, plot, plotBg(), stroke());

        // Axes (simple)

        sf::VertexArray axes(sf::Lines, 4);
        axes[0].position = {plot.left, plot.top + plot.height};
        axes[1].position = {plot.left + plot.width, plot.top + plot.height};
        axes[2].position = {plot.left, plot.top};
        axes[3].position = {plot.left, plot.top + plot.height};
        axes[0].color = axes[1].color = axes[2].color = axes[3].color = axesColor();
        window.draw(axes);

        // Courbe
        if (curve.size() >= 2) {
            float minX = 0.;
            float maxX = 1.;

            // Courbe numérique (bleu)
            sf::VertexArray line(sf::LineStrip, curve.size());
            for (size_t i = 0; i < curve.size(); ++i) {
                auto p = mapToPlot(curve[i], plot, minX, maxX, minY, maxY);
                line[i].position = p;
                line[i].color = accent();
            }
            window.draw(line);
            
            // Courbe analytique (rouge)
            if (curveAnalytique.size() >= 2) {
                sf::VertexArray lineAnalytique(sf::LineStrip, curveAnalytique.size());
                for (size_t i = 0; i < curveAnalytique.size(); ++i) {
                    auto p = mapToPlot(curveAnalytique[i], plot, minX, maxX, minY, maxY);
                    lineAnalytique[i].position = p;
                    lineAnalytique[i].color = Red;
                }
                window.draw(lineAnalytique);
            }
        }

        // Texte d'information et legendes un peu partout
        if (!font.getInfo().family.empty()) {
            char info[256];

            // Texte d'information en bas à gauche du graphique
            std::snprintf(info, sizeof(info), "Equation de Chaleur 1D: u(t,x)=  a t=%.4f s (x dans [0,1])", currentTime);
            drawText(window, font, info, {plotArea.left + 24., plotArea.top + plotArea.height - 28.}, 14, infoText());

            // Paramètres affichés en haut à gauche du graphique
            char paramInfo[256];
            std::snprintf(paramInfo, sizeof(paramInfo), "n=%d, h=%.5f, dt=%.6f", n, h, alpha.valeur * h * h / (2.0 * mu.valeur));
            drawText(window, font, paramInfo, {plotArea.left + 24., plotArea.top + 6.}, 12, paramText());
            
            // Légende
            drawText(window, font, "Bleu: Solution numerique : type gradient conjugué", {plotArea.left + 24., plotArea.top + 22.}, 12, Blue);
            drawText(window, font, "Rouge: Solution analytique u(t,x) = (1/sqrt(1+16834*t*mu)exp(-4096(x-1/2)²/(1+16834*t*mu) )", {plotArea.left + 24., plotArea.top + 36.}, 12, Red);
            drawText(window,font, "On est a très très petite Echelle (Ecart entre bleu et rouge = erreur d'approximation entre les deux) ", {plotArea.left + 24., plotArea.top + 50.}, 12, White);
            drawText(window, font, running ? "Etat: EN COURS" : "Etat: ARRETE", {padding, leftPanel.height - 34.}, 14, running ? statusRunning() : statusStopped());
        }
        window.display();
    }
    return 0;
}
