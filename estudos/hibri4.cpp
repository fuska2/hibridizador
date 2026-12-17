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
    std::string cor;     // vazio = usar a escala de calor
};

double tamanho(Vec3 v) {
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

// Camada 2 de um atomo com carga efetiva Z:  psi = cs * psi_2s + (cp . r) * psi_2p
// (cs = quanto de 2s; cx, cy, cz = quanto de 2p e em que direcao)
double camada2(Vec3 p, double Z, double cs, double cx, double cy, double cz) {
    double r = tamanho(p);
    double parteS = cs * (Z * r - 2);
    double parteP = Z * (cx * p.x + cy * p.y + cz * p.z);
    return std::exp(-Z * r / 2) * (parteS + parteP);
}

// Um orbital do hidrogenio pelo nome (sem normalizacao)
double psiOrb(Vec3 p, std::string nome) {
    double r = tamanho(p);
        double Zc = 3.25;                       // carga efetiva do carbono (regras de Slater)
    if (nome == "C2s")  return camada2(p, Zc, 1, 0, 0, 0);
    if (nome == "C2pz") return camada2(p, Zc, 0, 0, 0, 1);
    if (nome == "sp")   return camada2(p, Zc, 1 / std::sqrt(2.0), 0, 0, 1 / std::sqrt(2.0));
    if (nome == "sp2")  return camada2(p, Zc, 1 / std::sqrt(3.0), 0, 0, std::sqrt(2.0 / 3));
    if (nome == "sp3")  return camada2(p, Zc, 0.5, 0, 0, std::sqrt(3.0) / 2);
    // os 4 hibridos sp3, apontando para as pontas de um tetraedro
    double b = std::sqrt(3.0) / 2;
    if (nome == "sp3_1") return camada2(p, Zc, 0.5, 0, 0, b);
    if (nome == "sp3_2") return camada2(p, Zc, 0.5, b * 0.8165, b * 0.4714, b * -0.3333);
    if (nome == "sp3_3") return camada2(p, Zc, 0.5, b * -0.8165, b * 0.4714, b * -0.3333);
    if (nome == "sp3_4") return camada2(p, Zc, 0.5, 0, b * -0.9428, b * -0.3333);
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
        std::string cor = pontos[i].cor;
        if (cor == "") cor = corCalor(t);
        double opacidade = 0.25 + 0.6 * t; 
        svg << "<circle cx='" << px << "' cy='" << py << "' r='1.6' fill='" << cor << "' fill-opacity='" << opacidade << "'/>" << std::endl;
    }
    svg << "</svg>" << std::endl;
}

// Sorteia a nuvem de um orbital e salva a imagem
// Tamanho da caixa e zoom de cada orbital
void caixaEZoom(std::string nome, double& L, double& zoom) {
    L = 6; zoom = 50;                                    // hidrogenio 1s
    if (nome[0] == '2') { L = 15; zoom = 20; }
    if (nome[0] == '3') { L = 25; zoom = 12; }
    if (nome[0] == 'C' || nome[0] == 's') { L = 4.5; zoom = 60; }   // carbono: orbitais compactos
}

// Sorteia 'quero' pontos de um orbital (metodo da rejeicao)
std::vector<Ponto> amostrar(std::string nome, int quero, double L, std::string cor, std::mt19937& gerador) {
    std::uniform_real_distribution<double> caixa(-L, L);
    std::uniform_real_distribution<double> zeroAum(0.0, 1.0);

    Vec3 nucleo = {0, 0, 0};
    double M = psiOrb(nucleo, nome) * psiOrb(nucleo, nome);
    for (int i = 0; i < 200000; i++) {
        Vec3 p = {caixa(gerador), caixa(gerador), caixa(gerador)};
        double v = psiOrb(p, nome);
        if (v * v > M) M = v * v;
    }
    M = M * 1.2;

    std::vector<Ponto> nuvem;
    while ((int)nuvem.size() < quero) {
        Vec3 p = {caixa(gerador), caixa(gerador), caixa(gerador)};
        double psi2 = psiOrb(p, nome) * psiOrb(p, nome);
        if (zeroAum(gerador) * M < psi2) {
            Ponto novo = {p, psi2, cor};
            nuvem.push_back(novo);
        }
    }
    return nuvem;
}

void salvarEAbrir(std::string arquivo, std::vector<Ponto> nuvem, double zoom) {
    salvarSVG(arquivo, nuvem, zoom);
    std::cout << "Imagem salva em " << arquivo << std::endl;
    std::system(("start " + arquivo).c_str());
}

void gerarOrbital(std::string nome, std::mt19937& gerador) {
    double L, zoom;
    caixaEZoom(nome, L, zoom);
    salvarEAbrir("orbital_" + nome + ".svg", amostrar(nome, 8000, L, "", gerador), zoom);
}

// Os 4 hibridos sp3 juntos, cada um de uma cor
void gerarSp3Todos(std::mt19937& gerador) {
    std::string nomes[4] = {"sp3_1", "sp3_2", "sp3_3", "sp3_4"};
    std::string cores[4] = {"#4cc9ff", "#ff9f5c", "#b38cff", "#4dffc3"};
    std::vector<Ponto> todos;
    for (int i = 0; i < 4; i++) {
        std::vector<Ponto> nuvem = amostrar(nomes[i], 4000, 4.5, cores[i], gerador);
        todos.insert(todos.end(), nuvem.begin(), nuvem.end());   // junta na lista geral
    }
    salvarEAbrir("orbital_sp3todos.svg", todos, 60);
}

int main() {
    std::mt19937 gerador(7);
    std::string nome;

     while (true) {
        std::cout << std::endl << "Hidrogenio: 1s 2s 2pz 2px 3s 3pz 3dz2 3dxz" << std::endl;
        std::cout << "Carbono:    C2s C2pz sp sp2 sp3 sp3todos" << std::endl;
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