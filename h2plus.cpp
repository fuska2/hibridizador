#include <iostream>
#include <cmath>
#include <fstream>
#include <random>
#include <string>

// H2+ : um eletron, dois protons separados por R (unidades atomicas: bohr e hartree)
// Orbital molecular: psi = (phiA +- phiB) / raiz(2 +- 2S),  phi = 1s do H

const double PI = 3.14159265358979;
const double HARTREE_EV = 27.2114;     // 1 hartree em eletron-volts

// Integrais da LCAO (formulas exatas para dois orbitais 1s)
double S(double R) { return std::exp(-R) * (1 + R + R * R / 3); }      // sobreposicao <A|B>
double J(double R) { return 1 / R - std::exp(-2 * R) * (1 + 1 / R); } // atracao do eletron em A pelo proton B
double K(double R) { return std::exp(-R) * (1 + R); }                 // integral de troca (ressonancia)

// Energia total (eletron + repulsao entre os protons)
double energiaLigante(double R)     { return -0.5 + 1 / R - (J(R) + K(R)) / (1 + S(R)); }
double energiaAntiligante(double R) { return -0.5 + 1 / R - (J(R) - K(R)) / (1 - S(R)); }

// Desenha as duas curvas num SVG: R de 0.5 a 8 bohr na horizontal, energia em eV na vertical
void salvarGrafico(std::string nome) {
    std::ofstream svg(nome);
    double x0 = 60, y0 = 340, largura = 500, altura = 300;      // area do grafico em pixels
    double Rmin = 0.5, Rmax = 8, Emin = -16.5, Emax = -9;        // limites dos eixos (eV)
    svg << "<svg xmlns='http://www.w3.org/2000/svg' width='600' height='400' font-family='sans-serif' font-size='12'>\n";
    svg << "<rect width='600' height='400' fill='black'/>\n";
    // linha de referencia: atomo de H + proton separados (-13.6 eV)
    double yRef = y0 - (-13.606 - Emin) / (Emax - Emin) * altura;
    svg << "<line x1='" << x0 << "' y1='" << yRef << "' x2='" << x0 + largura << "' y2='" << yRef
        << "' stroke='#666' stroke-dasharray='4 4'/>\n";
    svg << "<text x='" << x0 + largura - 120 << "' y='" << yRef - 6 << "' fill='#aaa'>H + H+ (-13,6 eV)</text>\n";

    std::string cores[2] = {"#4cc9ff", "#ff7a3d"};
    for (int c = 0; c < 2; c++) {
        svg << "<polyline fill='none' stroke-width='2.5' stroke='" << cores[c] << "' points='";
        for (double R = Rmin; R <= Rmax; R = R + 0.05) {
            double E = (c == 0 ? energiaLigante(R) : energiaAntiligante(R)) * HARTREE_EV;
            if (E > Emax) continue;                               // fora do grafico
            double px = x0 + (R - Rmin) / (Rmax - Rmin) * largura;
            double py = y0 - (E - Emin) / (Emax - Emin) * altura;
            svg << px << "," << py << " ";
        }
        svg << "'/>\n";
    }
    // eixos e legendas
    svg << "<line x1='" << x0 << "' y1='" << y0 << "' x2='" << x0 + largura << "' y2='" << y0 << "' stroke='#888'/>\n";
    svg << "<line x1='" << x0 << "' y1='" << y0 << "' x2='" << x0 << "' y2='" << y0 - altura << "' stroke='#888'/>\n";
    for (int R = 1; R <= 8; R++) {
        double px = x0 + (R - Rmin) / (Rmax - Rmin) * largura;
        svg << "<text x='" << px - 4 << "' y='" << y0 + 18 << "' fill='#aaa'>" << R << "</text>\n";
    }
    for (int E = -16; E <= -9; E = E + 2) {
        double py = y0 - (E - Emin) / (Emax - Emin) * altura;
        svg << "<text x='" << x0 - 30 << "' y='" << py + 4 << "' fill='#aaa'>" << E << "</text>\n";
    }
    svg << "<text x='" << x0 + 200 << "' y='" << y0 + 40 << "' fill='#ddd'>distancia R (bohr)</text>\n";
    svg << "<text x='10' y='30' fill='#ddd'>energia (eV)</text>\n";
    svg << "<text x='" << x0 + 330 << "' y='60' fill='#ff7a3d'>antiligante (sigma*)</text>\n";
    svg << "<text x='" << x0 + 330 << "' y='80' fill='#4cc9ff'>ligante (sigma)</text>\n";
    svg << "</svg>\n";
}

int main() {
    // 1) Tabela e minimo da curva ligante
    std::ofstream csv("docs/dados/h2plus.csv");
    csv << "R_bohr,E_ligante_eV,E_antiligante_eV" << std::endl;
    double melhorR = 0, melhorE = 1e9;
    for (double R = 0.5; R <= 8.0; R = R + 0.01) {
        double Eb = energiaLigante(R), Ea = energiaAntiligante(R);
        csv << R << "," << Eb * HARTREE_EV << "," << Ea * HARTREE_EV << std::endl;
        if (Eb < melhorE) { melhorE = Eb; melhorR = R; }
    }
    double De = (-0.5 - melhorE) * HARTREE_EV;    // energia para separar em H + H+
    std::cout << "Sobreposicao S em R = 2: " << S(2.0) << std::endl;
    std::cout << "Distancia de equilibrio: " << melhorR << " bohr = " << melhorR * 0.529 << " angstrom" << std::endl;
    std::cout << "Energia de ligacao De: " << De << " eV" << std::endl;
    std::cout << "Valores exatos do H2+:  2.00 bohr e 2.79 eV" << std::endl;

    // 2) Conferir S por Monte Carlo: media de phiA*phiB/q com pontos sorteados de q = |phiA|^2
    std::mt19937 gerador(3);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    double R = 2.0, soma = 0;
    int N = 1000000;
    for (int i = 0; i < N; i++) {
        // sorteia um ponto da nuvem 1s centrada em A (origem): r ~ Gamma(3, 1/2)
        double r = -(std::log(1 - u(gerador)) + std::log(1 - u(gerador)) + std::log(1 - u(gerador))) / 2;
        double cz = 2 * u(gerador) - 1;                 // cosseno do angulo com o eixo z
        double z = r * cz, rho = r * std::sqrt(1 - cz * cz);
        double rB = std::sqrt(rho * rho + (z - R) * (z - R));
        soma = soma + std::exp(-rB) / std::exp(-r);     // phiB / phiA
    }
    std::cout << "S(2) por Monte Carlo: " << soma / N << std::endl;

    salvarGrafico("h2plus.svg");
    std::cout << "Salvos: h2plus.csv e h2plus.svg" << std::endl;
    return 0;
}