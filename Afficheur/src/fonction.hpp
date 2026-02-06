#pragma once
#include <SFML/Graphics.hpp>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

extern sf::Color Green;
extern sf::Color Red;
extern sf::Color Grey;
extern sf::Color DarkGrey;
extern sf::Color Blue;
extern sf::Color White;
extern sf::Color Black;
extern sf::Color Yellow;

struct Button {
    sf::FloatRect bounds;
    std::string label;
    bool hovered = false;

    bool contains(sf::Vector2f p) const { return bounds.contains(p); }
};
struct Param {
    std::string Nom;
    float valeur;
    float step;
    float minV;
    float maxV;
};

struct ParamRow {
        Button moins;
        Button plus;
        sf::FloatRect valueBox;
        Param* param = nullptr;
    };

// FR : Condition initiale pour l'équation de la chaleur
// EN : initial condition for the heat equation
std::vector<double> conditionInitiale(int n, double h, double k);
std::vector<double> solutionAnalytique(int n, double h, double t, double mu, double k);


// FR : Fonctions de dessin
// EN : Drawing functions
void drawRect(sf::RenderTarget& rt, sf::FloatRect r, sf::Color fill, sf::Color outline, float outlineThickness = 1.);
void drawText(sf::RenderTarget& rt, const sf::Font& font, const std::string& t, sf::Vector2f pos, unsigned size, sf::Color c);
void drawButton(sf::RenderTarget& rt, const sf::Font& font, const Button& b);

// FR : Condition initiale pour l'équation de la chaleur
// EN : create the profile curve from u values
std::vector<sf::Vector2f> makeProfileCurve(const std::vector<double>& u, double h);

// FR :Calcule les valeur minimum et maximum de y
//EN : compute the minimum and maximum y values
void computeMinMaxY(const std::vector<sf::Vector2f>& pts, float& outMinY, float& outMaxY);

// FR: associe les coordonnées des donées au valeur du graphique
// EN : map data coordinates to plot coordinates
sf::Vector2f mapToPlot(sf::Vector2f data, sf::FloatRect plot, float minX, float maxX, float minY, float maxY);

// FR :Fonction de réinitialisation de la simulation
// En : reset the simulation
void resetSimulation(int& n, double& h, Param& nParam, Param& kInit,std::vector<double>& u0, std::vector<double>& u,std::vector<sf::Vector2f>& curve, float& minY, float& maxY,double& currentTime) ;

// FR :Fonction pour vérifier si un bouton est cliqué
// EN : check if a button is clicked
bool clickButton(Button& b, sf::Vector2f mp);

// Fr :Fonction pour mettre à jour l'état de survol d'un bouton
// EN : update the hover state of a button
void setHover(Button& b, sf::Vector2f mp);


namespace {
    // Les couleurs de l'interface
    // UI colors
static sf::Color bg() { return Blue; }
static sf::Color stroke() { return DarkGrey; }
static sf::Color textCol() { return White; }
static sf::Color accent() { return Blue; }

static sf::Color btnHover() { return DarkGrey; }
static sf::Color btnNormal() { return Grey; }
static sf::Color leftPanelBg() { return DarkGrey; } 

static sf::Color valueBoxBg() { return Black; }

static sf::Color plotAreaBg() { return Black; }
static sf::Color plotBg() { return Black; }
static sf::Color axesColor() { return White; }

static sf::Color infoText() { return Grey; }
static sf::Color paramText() { return White; } 

static sf::Color statusRunning() { return Green; }
static sf::Color statusStopped() { return Red; }

} 