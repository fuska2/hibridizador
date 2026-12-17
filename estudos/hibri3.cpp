#include <iostream>
#include <cmath>
#include <random>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>

const double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
};

struct Ponto {
    Vec3 pos;
    double densidade;
};

double tamanho(Vec3 v) {
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

double psi1s(Vec3 p) {
    return std::exp(-tamanho(p)) / std::sqrt(PI);
}

// escala de calor: t = 0 (frio, azul) ate t = 1 (quente, amarelo claro)
std::string corCalor(double t) {
    double cores[5][3] = {{40, 60, 225}, {130, 50, 255}, {230, 50, 120}, {255, 120, 40}, {255, 235, 150}};
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    double pos = t*4;  // em qual trecho da escala estamos (0 a 4)
    int i = (int)pos; // cor de baixo
    if (i > 3) i = 3; // quanto andar ate a cor de cima (0 a 1)
    double f = pos - i;
    int r = (int)(cores[i][0] + (cores[i + 1][0] - cores[i][0]) * f);
    int g = (int)(cores[i][1] + (cores[i + 1][1] - cores[i][1]) * f);
    int b = (int)(cores[i][2] + (cores[i + 1][2] - cores[i][2]) * f);
    return "rgb(" + std::to_string(r) + "," + std::to_string(g) + "," + std::to_string(b) + ")";
}

void salvarSVG(std::string nome, std::vector<Ponto> pontos, double zoom) {
    std::vector<double> logs;
    for (int i = 0; i < (int)pontos.size(); ++i) {
        logs.push_back(std::log(pontos[i].densidade));
    }
    std::sort(logs.begin(), logs.end()); //ordena do menor para o maior
    double menor = logs[(int)(0.05 * logs.size())]; 
    double maior = logs[(int)(0.99 * logs.size())]; 

    std::ofstream svg(nome);
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"600\" height=\"600\">" << std::endl;
    svg << "<rect width='600' height='600' fill='black'/>" << std::endl;
    for (int i = 0; i < (int)pontos.size(); i++) {
        double px = 300 + pontos[i].pos.x * zoom; // centro da imagem = origem
        double py = 300 - pontos[i].pos.z * zoom;
        double t = (std::log(pontos[i].densidade) - menor) / (maior - menor);
        if (t < 0) t = 0;
        if (t > 1) t = 1;
        std::string cor = corCalor(t);
        double opacidade = 0.25 + 0.6 * t; 
        svg << "<circle cx='" << px << "' cy='" << py << "' r='1.6' fill='" << cor << "' fill-opacity='" << opacidade << "'/>" << std::endl;
    }
    svg << "</svg>" << std::endl;
}

int main() {
    std::mt19937 gerador(7);
    std::uniform_real_distribution<double> caixa(-6.0, 6.0); // cubo de -6 a 6 bohr
    std::uniform_real_distribution<double> zeroAum(0.0, 1.0); // numeros entre -1 e 1

    double M = 1.0 / PI; // valor maximo da funcao psi1s^2 que fica no nucleo onde psi1s = 1/sqrt(pi)
    std::vector<Ponto> nuvem; 
    int quero = 5000;    // quantos pontos na nuvem
    while ((int)nuvem.size() < quero) {
        Vec3 p = {caixa(gerador), caixa(gerador), caixa(gerador)};
        double psi2 = psi1s(p) * psi1s(p);
        
        if (zeroAum(gerador) * M < psi2) {
            Ponto novo = {p, psi2};
            nuvem.push_back(novo);
        }
    }
    salvarSVG("orbital1s.svg", nuvem, 50.0);  // 50 pixels por bohr
    std::cout << "Imagem salva em orbital1s.svg. Abra no navegador" << std::endl;
    return 0;
}
 