#include <SFML/Graphics.hpp>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>


std::vector<double> conditionInitiale(int n, double h, double k) {
    std::vector<double> u0(n);
    for(int i = 0; i < n; i++) {
        double x = (i+1)*h;
        u0[i] = std::exp(-k*(x-0.5)*(x-0.5));
    }
    return u0;
}

sf::Color Green = sf::Color(140, 240, 160);
sf::Color Red = sf::Color(240, 140, 140);

sf::Color Grey = sf::Color(150, 150, 180);
sf::Color DarkGrey = sf::Color(80, 80, 90);

sf::Color Blue = sf::Color(180, 180, 255);

sf::Color White = sf::Color(255, 255, 255);
sf::Color Black = sf::Color(22, 22, 28);
sf::Color Yellow = sf::Color(255, 255, 0);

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

namespace {
// Les couleurs de l'interface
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

void drawRect(sf::RenderTarget& rt, sf::FloatRect r, sf::Color fill, sf::Color outline, float outlineThickness) {
    sf::RectangleShape s;
    s.setPosition({r.left, r.top});
    s.setSize({r.width, r.height});
    s.setFillColor(fill);
    s.setOutlineColor(outline);
    s.setOutlineThickness(outlineThickness);
    rt.draw(s);
}


void drawText(sf::RenderTarget& rt, const sf::Font& font, const std::string& t, sf::Vector2f pos, unsigned size, sf::Color c) {
    sf::Text txt;
    txt.setFont(font);
    txt.setString(t);
    txt.setCharacterSize(size);
    txt.setFillColor(c);
    txt.setPosition(pos);
    rt.draw(txt);
}

void drawButton(sf::RenderTarget& rt, const sf::Font& font, const Button& b) {
    auto fill = b.hovered ? btnHover() : btnNormal();
    drawRect(rt, b.bounds, fill, stroke(), 1.f);

    // Texte du bouton
    sf::Text t;
    t.setFont(font);
    t.setString(b.label);
    t.setCharacterSize(16);
    t.setFillColor(textCol());

    // Centrage du texte
    auto local = t.getLocalBounds();
    float x = b.bounds.left + (b.bounds.width - local.width) / 2. - local.left;
    float y = b.bounds.top + (b.bounds.height - local.height) / 2. - local.top - 2.;
    t.setPosition({x, y});
    rt.draw(t);
}

// Condition initiale pour l'équation de la chaleur
std::vector<sf::Vector2f> makeProfileCurve(const std::vector<double>& u, double h) {
    const int n = u.size();
    std::vector<sf::Vector2f> pts;
    pts.reserve(n + 2);

    // pour x = 0 
    pts.push_back({0., 0.});
    
    // Points de la tridiagonale
    for (int i = 0; i < n; ++i) {
        double x = (i + 1) * h;
        pts.push_back({x, u[i]});
    }

    // pour x=1
    pts.push_back({1., 0.});
    return pts;
}

// Calcule les valeur minimum et maximum de y
void computeMinMaxY(const std::vector<sf::Vector2f>& pts, float& outMinY, float& outMaxY) {
    // Gestion du cas vide
    if (pts.empty()){
        outMinY = -1.;
        outMaxY = 1.;
        return;
    }

    outMinY = pts[0].y;
    outMaxY = pts[0].y;

    for (auto& p : pts){
        outMinY = std::min(outMinY, p.y);
        outMaxY = std::max(outMaxY, p.y);
    }
    // Éviter une plage nulle
    if (std::abs(outMaxY - outMinY) < 1e-6) {
        outMinY -= 1.;
        outMaxY += 1.;
    }
}

// associe les coordonnées des donées au valeur du graphique
sf::Vector2f mapToPlot(sf::Vector2f data, sf::FloatRect plot, float minX, float maxX, float minY, float maxY) {
    float nx = (data.x - minX) / (maxX - minX);
    float ny = (data.y - minY) / (maxY - minY);

    // Coordonnées dans le repère
    float px = plot.left + nx * plot.width;
    float py = plot.top + (1.f - ny) * plot.height;
    return {px, py};
}

// Fonction de réinitialisation de la simulation
void resetSimulation(int& n, double& h, Param& nParam, Param& kInit,std::vector<double>& u0, std::vector<double>& u,std::vector<sf::Vector2f>& curve, float& minY, float& maxY,double& currentTime) {
    n = nParam.valeur;
    if (n < 2) n = 2;
    h = 1.0 / (n + 1);
    
    u0 = conditionInitiale(n, h, kInit.valeur);
    u = u0;
    curve = makeProfileCurve(u, h);
    computeMinMaxY(curve, minY, maxY);
    currentTime = 0.0;
}

// Fonction pour vérifier si un bouton est cliqué
bool clickButton(Button& b, sf::Vector2f mp) {
    return b.contains(mp);
}

// Fonction pour mettre à jour l'état de survol d'un bouton
void setHover(Button& b, sf::Vector2f mp) {
    b.hovered = b.contains(mp);
}


// Solution donner dans l'enoncer du DM 
std::vector<double> solutionAnalytique(int n, double h, double t, double mu, double k) {
    std::vector<double> u_exact(n);
    double denominator = 1.0 + k * 4.0 * t * mu;
    double amplitude = 1.0 / std::sqrt(denominator);
    
    for(int i = 0; i < n; i++) {
        double x = (i+1)*h;
        u_exact[i] = amplitude * std::exp(-k * (x - 0.5) * (x - 0.5) / denominator);
    }
    return u_exact;
}
