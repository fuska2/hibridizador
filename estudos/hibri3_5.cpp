#include <iostream>
#include <cmath>
#include <random>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>
#include <cstdlib>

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

// Um orbital do hidrogenio pelo nome (sem normalizacao)
double psiOrb(Vec3 p, std::string nome) {
    double r = tamanho(p);
    if (nome == "1s")   return std::exp(-r);
    if (nome == "2s")   return (2 - r) * std::exp(-r / 2);
    if (nome == "2pz")  return p.z * std::exp(-r / 2);
    if (nome == "2px")  return p.x * std::exp(-r / 2);
    if (nome == "3s")   return (27 - 18 * r + 2 * r * r) * std::exp(-r / 3);
    if (nome == "3pz")  return p.z * (6 - r) * std::exp(-r / 3);
    if (nome == "3dz2") return (3 * p.z * p.z - r * r) * std::exp(-r / 3);
    if (nome == "3dxz") return p.x * p.z * std::exp(-r / 3);
    return 0;   // nome desconhecido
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

// Sorteia a nuvem de um orbital e salva a imagem
void gerarOrbital(std::string nome, std::mt19937& gerador) {
    int n = nome[0] - '0';                 // primeiro caractere: '1', '2' ou '3' vira o numero 1, 2 ou 3
    double L = 6, zoom = 50;               // tamanho da caixa e zoom, conforme a camada
    if (n == 2) { L = 15; zoom = 20; }
    if (n == 3) { L = 25; zoom = 12; }

    std::uniform_real_distribution<double> caixa(-L, L);
    std::uniform_real_distribution<double> zeroAum(0.0, 1.0);

    // estimar o maior |psi|^2 (M): o nucleo e muitos pontos ao acaso
    Vec3 nucleo = {0, 0, 0};
    double M = psiOrb(nucleo, nome) * psiOrb(nucleo, nome);
    for (int i = 0; i < 200000; i++) {
        Vec3 p = {caixa(gerador), caixa(gerador), caixa(gerador)};
        double v = psiOrb(p, nome);
        if (v * v > M) M = v * v;
    }
    M = M * 1.2;

    std::vector<Ponto> nuvem;
    int quero = 8000;
    while ((int)nuvem.size() < quero) {
        Vec3 p = {caixa(gerador), caixa(gerador), caixa(gerador)};
        double psi2 = psiOrb(p, nome) * psiOrb(p, nome);
        if (zeroAum(gerador) * M < psi2) {
            Ponto novo = {p, psi2};
            nuvem.push_back(novo);
        }
    }

    std::string arquivo = "orbital_" + nome + ".svg";
    salvarSVG(arquivo, nuvem, zoom);
    std::cout << "Imagem salva em " << arquivo << std::endl;
    std::system(("start " + arquivo).c_str());   // abre a imagem no navegador
}

int main() {
    std::mt19937 gerador(7);
    std::string nome;

    while (true) {
        std::cout << std::endl << "Orbitais: 1s 2s 2pz 2px 3s 3pz 3dz2 3dxz" << std::endl;
        std::cout << "Qual orbital voce quer ver? (digite sair para terminar): ";
        std::cin >> nome;

        if (nome == "sair") break;                       // sai do laco
        Vec3 teste = {0.3, 0.2, 0.7};
        if (psiOrb(teste, nome) == 0) {                  // a funcao devolve 0 para nomes desconhecidos
            std::cout << "Nao conheco o orbital " << nome << ". Tente de novo." << std::endl;
            continue;                                    // volta para o inicio do laco
        }
        gerarOrbital(nome, gerador);
    }
    std::cout << "Ate mais!" << std::endl;
    return 0;
}