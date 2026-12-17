#include <iostream>
#include <cmath>
#include <random>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>
#include <cstdlib>
#include <iomanip>

bool abrirNoNavegador = true; //variavel global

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


const Vec3 DIRECAO[4] = {{0, 0, 1},
                        {0.8165, 0.4714, -0.3333},
                        {-0.8165, 0.4714, -0.3333},
                        {0, -0.9428, -0.3333}};
const double LIGACAO_CH = 1.09 / 0.529;  // C-H = 1,09 angstrom em bohr

// onde fica o hidrogenio da ligacao i (0 a 3)
Vec3 posicaoH(int i) {
    return {DIRECAO[i].x * LIGACAO_CH, DIRECAO[i].y * LIGACAO_CH, DIRECAO[i].z * LIGACAO_CH};
}

// 1s do hidrogenio centrado em qualquer ponto (normalizado)
double psi1sEm(Vec3 p, Vec3 nucleo) {
    Vec3 d = {p.x - nucleo.x, p.y - nucleo.y, p.z - nucleo.z};
    return std::exp(-tamanho(d)) / std::sqrt(PI);
}

// ligacao C-H numero i: psi = hibrido sp3 do carbono + 1s do hidrogenio (LCAO)
// sinal = +1 ligante, -1 antichligante
double ligacaoCH(Vec3 p, int i, double sinal) {
    double Zc = 3.25;
    double k = std::pow(Zc, 1.5) / (4 * std::sqrt(2 * PI));   // normalizacao da camada 2
    double b = std::sqrt(3.0) / 2;
    double hibrido = k * camada2(p, Zc, 0.5, b * DIRECAO[i].x, b * DIRECAO[i].y, b * DIRECAO[i].z);
    return hibrido + sinal * psi1sEm(p, posicaoH(i));
}

// ===== Etapa 10: polarizacao (agua) =====
// Eletronegatividade de Pauling: quanto cada atomo "puxa" os eletrons de uma ligacao
double eletroneg(std::string el) {
    if (el == "H") return 2.20;
    if (el == "C") return 2.55;
    if (el == "N") return 3.04;
    if (el == "O") return 3.44;
    return 2.0;
}

// Pesos da ligacao X-H pela regra de Pauling:
//   carater ionico I = 1 - e^(-dif^2/4)
//   cX = raiz((1+I)/2) para o atomo central, cH = raiz((1-I)/2) para o H
void pesosLigacao(std::string el, double& cX, double& cH, double& carga) {
    double dif = eletroneg(el) - eletroneg("H");
    double I = 1 - std::exp(-dif * dif / 4);
    if (dif < 0) I = -I;                 // se o H for o mais eletronegativo
    cX = std::sqrt((1 + I) / 2);
    cH = std::sqrt((1 - I) / 2);
    carga = I;                           // eletrons que passam do H para o atomo central
}

const double LIGACAO_OH = 0.96 / 0.529;   // O-H = 0,96 angstrom, em bohr

Vec3 posicaoHagua(int i) {
    return {DIRECAO[i].x * LIGACAO_OH, DIRECAO[i].y * LIGACAO_OH, DIRECAO[i].z * LIGACAO_OH};
}

// Hibrido sp3 do oxigenio na direcao i (normalizado)
double hibridoO(Vec3 p, int i) {
    double Zo = 4.55;                                          // carga efetiva do oxigenio
    double k = std::pow(Zo, 1.5) / (4 * std::sqrt(2 * PI));
    double b = std::sqrt(3.0) / 2;
    return k * camada2(p, Zo, 0.5, b * DIRECAO[i].x, b * DIRECAO[i].y, b * DIRECAO[i].z);
}

// Ligacao O-H na direcao i; polar = true usa os pesos de Pauling, false usa pesos iguais
double ligacaoOH(Vec3 p, int i, bool polar) {
    double cO = 1, cH = 1, carga;
    if (polar) pesosLigacao("O", cO, cH, carga);
    return cO * hibridoO(p, i) + cH * psi1sEm(p, posicaoHagua(i));
}
// prepare-se para 50 linhas de if
// Um orbital do hidrogenio pelo nome (sem normalizacao)
double psiOrb(Vec3 p, std::string nome) {
    double r = tamanho(p);
        double Zc = 3.25;                       // carga efetiva do carbono (regras de Slater)
    if (nome == "OH")      return ligacaoOH(p, 0, false);   // O-H para cima, pesos iguais
    if (nome == "OHpolar") return ligacaoOH(p, 0, true);    // O-H para cima, polarizada
    if (nome == "OH_2")    return ligacaoOH(p, 2, true);    // as 2 ligacoes da agua
    if (nome == "OH_3")    return ligacaoOH(p, 3, true);
    if (nome == "Opar_0")  return hibridoO(p, 0);           // os 2 pares isolados
    if (nome == "Opar_1")  return hibridoO(p, 1);
    if (nome == "CH")     return ligacaoCH(p, 0, +1);    // uma ligacao C-H, para cima
    if (nome == "CHanti") return ligacaoCH(p, 0, -1);    // a mesma, antiligante
    if (nome == "CH_1")   return ligacaoCH(p, 0, +1);    // as 4 ligacoes do metano
    if (nome == "CH_2")   return ligacaoCH(p, 1, +1);
    if (nome == "CH_3")   return ligacaoCH(p, 2, +1);
    if (nome == "CH_4")   return ligacaoCH(p, 3, +1);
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

void salvarSVG(std::string nome, std::vector<Ponto> pontos, double zoom, std::vector<Vec3> nucleos = {}) {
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
        // marca os nucleos com um pontinho branco
    for (int i = 0; i < (int)nucleos.size(); i++) {
        svg << "<circle cx='" << 300 + nucleos[i].x * zoom << "' cy='" << 300 - nucleos[i].z * zoom
            << "' r='4' fill='white'/>" << std::endl;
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
    if (nome[0] == 'C' && nome[1] == 'H') { L = 6.5; zoom = 40; }   // ligacao: precisa caber o H
    if (nome[0] == 'O') { L = 6; zoom = 45; }                         // oxigenio e agua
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

void salvarJSON(std::string arquivo, std::string nome, std::vector<Ponto> pontos, std::vector<Vec3> nucleos) {
    std::ofstream json(arquivo);
    if (!json) {                                   // a pasta nao existe?
        std::cout << "ERRO: nao consegui criar " << arquivo << ". A pasta docs/nuvens existe?" << std::endl;
        return;
    }
    json << std::fixed << std::setprecision(3);

    json << "{\"nome\": \"" << nome << "\",\n";
    json << " \"nucleos\": [";
    for (int i = 0; i < (int)nucleos.size(); i++) {
        if (i > 0) json << ", ";
        json << "[" << nucleos[i].x << ", " << nucleos[i].y << ", " << nucleos[i].z << "]";
    }
    json << "],\n";

    json << " \"pontos\": [";
    for (int i = 0; i < (int)pontos.size(); i++) {
        if (i > 0) json << ",";
        if (i % 4 == 0) json << "\n  ";            // quebra a linha de vez em quando
        json << "[" << pontos[i].pos.x << "," << pontos[i].pos.y << "," << pontos[i].pos.z << ","
             << std::scientific << pontos[i].densidade << std::fixed << "]";
    }
    json << "]";

    bool temCor = false;                           // algum ponto tem cor propria?
    for (int i = 0; i < (int)pontos.size(); i++) {
        if (pontos[i].cor != "") temCor = true;
    }
    if (temCor) {
        json << ",\n \"cores\": [";
        for (int i = 0; i < (int)pontos.size(); i++) {
            if (i > 0) json << ",";
            if (i % 8 == 0) json << "\n  ";
            json << "\"" << pontos[i].cor << "\"";
        }
        json << "]";
    }
    json << "\n}\n";
    std::cout << "JSON salvo em " << arquivo << std::endl;
}

void salvarEAbrir(std::string arquivo, std::vector<Ponto> nuvem, double zoom, std::vector<Vec3> nucleos = {}) {
    salvarSVG(arquivo, nuvem, zoom, nucleos);
    std::cout << "Imagem salva em " << arquivo << std::endl;

    // orbital_sp3.svg -> docs/nuvens/sp3.json
    std::string nome = arquivo.substr(8, arquivo.size() - 8 - 4);
    salvarJSON("docs/nuvens/" + nome + ".json", nome, nuvem, nucleos);

    if (abrirNoNavegador) std::system(("start " + arquivo).c_str());
}

void gerarOrbital(std::string nome, std::mt19937& gerador) {
    double L, zoom;
    caixaEZoom(nome, L, zoom);
    std::vector<Vec3> nucleos = {{0, 0, 0}};
    if (nome == "CH" || nome == "CHanti") nucleos.push_back(posicaoH(0));   // mostra onde fica o H
    if (nome == "OH" || nome == "OHpolar") nucleos.push_back(posicaoHagua(0));
    salvarEAbrir("orbital_" + nome + ".svg", amostrar(nome, 8000, L, "", gerador), zoom, nucleos);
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

// O metano: as 4 ligacoes C-H, cada uma de uma cor, com os nucleos marcados
void gerarMetano(std::mt19937& gerador) {
    std::string nomes[4] = {"CH_1", "CH_2", "CH_3", "CH_4"};
    std::string cores[4] = {"#4cc9ff", "#ff9f5c", "#b38cff", "#4dffc3"};
    std::vector<Ponto> todos;
    std::vector<Vec3> nucleos = {{0, 0, 0}};                 // o carbono
    for (int i = 0; i < 4; i++) {
        std::vector<Ponto> nuvem = amostrar(nomes[i], 5000, 6.5, cores[i], gerador);
        todos.insert(todos.end(), nuvem.begin(), nuvem.end());
        nucleos.push_back(posicaoH(i));                      // os hidrogenios
    }
    salvarEAbrir("orbital_metano.svg", todos, 40, nucleos);
}

// A agua: 2 ligacoes O-H polarizadas (cor de calor) + 2 pares isolados (amarelo)
void gerarAgua(std::mt19937& gerador) {
    std::vector<Ponto> todos;
    std::vector<Vec3> nucleos = {{0, 0, 0}};                     // o oxigenio
    std::string pares[2] = {"Opar_0", "Opar_1"};
    for (int i = 0; i < 2; i++) {
        std::vector<Ponto> nuvem = amostrar(pares[i], 4000, 4.0, "#ffd166", gerador);
        todos.insert(todos.end(), nuvem.begin(), nuvem.end());
    }
    std::string ligacoes[2] = {"OH_2", "OH_3"};
    for (int i = 0; i < 2; i++) {
        std::vector<Ponto> nuvem = amostrar(ligacoes[i], 5000, 6.0, "", gerador);
        todos.insert(todos.end(), nuvem.begin(), nuvem.end());
        nucleos.push_back(posicaoHagua(i + 2));                 // os hidrogenios
    }
    salvarEAbrir("orbital_agua.svg", todos, 45, nucleos);

    double cO, cH, q;
    pesosLigacao("O", cO, cH, q);
    std::cout << "Cada ligacao O-H: " << 100 * cO * cO << "% do par fica no O" << std::endl;
    std::cout << "Cargas parciais: O = -" << 2 * q << ", cada H = +" << q << std::endl;
}

void exportarTudo(std::mt19937& gerador) {
    abrirNoNavegador = false;
    std::string lista[12] = {"1s", "2s", "2pz", "3dz2", "3dxz", "C2s", "C2pz", "sp", "sp2", "sp3", "CH", "CHanti"};
    for (int i = 0; i < 12; i++) {
        gerarOrbital(lista[i], gerador);
    }
    gerarSp3Todos(gerador);
    gerarMetano(gerador);
    gerarAgua(gerador);
    abrirNoNavegador = true;
    std::cout << "Pronto: 15 nuvens em docs/nuvens" << std::endl;
}

int main() {
    std::mt19937 gerador(7);
    std::string nome;

     while (true) {
        std::cout << std::endl << "Hidrogenio: 1s 2s 2pz 2px 3s 3pz 3dz2 3dxz" << std::endl;
        std::cout << "Carbono:    C2s C2pz sp sp2 sp3 sp3todos" << std::endl;
        std::cout << "Ligacoes:   CH CHanti metano" << std::endl;
        std::cout << "Agua:       OH OHpolar agua" << std::endl;
        std::cout << "Qual orbital voce quer ver? (digite sair para terminar): ";
        std::cin >> nome;
        std::cout << "Site:       exportar (gera todas as nuvens para o navegador)" << std::endl;

        if (nome == "exportar") { exportarTudo(gerador); continue; }
        if (nome == "sair") break;                       // sai do laco
        if (nome == "sp3todos") { gerarSp3Todos(gerador); continue; }
        if (nome == "metano")   { gerarMetano(gerador);   continue; }
        if (nome == "agua")     { gerarAgua(gerador);     continue; }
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