#include <iostream>
#include <cmath>
#include <string>
#include <fstream>

// esse codigo segue o apendice B do livro Modern Quantum Chemistry de Szabo e Ostlund. Utilizei apenas para estudar e depois implementar o resto do codigo


// Hartree-Fock minimo (base STO-3G) para moleculas de 2 eletrons e 2 atomos: H2 e HeH+
// Baseado no programa do apendice B de Szabo & Ostlund, "Modern Quantum Chemistry".
// Unidades atomicas: distancias em bohr, energias em hartree.

const double PI = 3.14159265358979;

// STO-3G: cada orbital 1s de Slater vira a soma de 3 gaussianas
const double D[3] = {0.444635, 0.535328, 0.154329};   // coeficientes
const double A[3] = {0.109818, 0.405771, 2.22766};    // expoentes para zeta = 1

// Funcao de Boys F0(t), aparece nas integrais com 1/r
double F0(double t) {
    if (t < 1e-6) return 1 - t / 3;
    return 0.5 * std::sqrt(PI / t) * std::erf(std::sqrt(t));
}

// Integrais entre duas gaussianas s (a e b sao expoentes, RAB2 a distancia ao quadrado)
double sobreposicao(double a, double b, double RAB2) {
    return std::pow(PI / (a + b), 1.5) * std::exp(-a * b / (a + b) * RAB2);
}
double cinetica(double a, double b, double RAB2) {
    double m = a * b / (a + b);
    return m * (3 - 2 * m * RAB2) * std::pow(PI / (a + b), 1.5) * std::exp(-m * RAB2);
}
double atracao(double a, double b, double RAB2, double RCP2, double Zc) {
    return -2 * PI / (a + b) * F0((a + b) * RCP2) * std::exp(-a * b / (a + b) * RAB2) * Zc;
}
double repulsao(double a, double b, double c, double d, double RAB2, double RCD2, double RPQ2) {
    return 2 * std::pow(PI, 2.5) / ((a + b) * (c + d) * std::sqrt(a + b + c + d))
         * F0((a + b) * (c + d) * RPQ2 / (a + b + c + d))
         * std::exp(-a * b * RAB2 / (a + b) - c * d * RCD2 / (c + d));
}

// Resultado de um calculo
struct Resultado {
    double energia;      // energia total (hartree)
    double c1, c2;       // coeficientes do orbital ocupado
    double carga1;       // carga parcial do atomo 1 (populacao de Mulliken)
    int iteracoes;
};

// Hartree-Fock para 2 eletrons: atomo 1 (carga Z1, zeta1) na origem e atomo 2 (Z2, zeta2) a distancia R
Resultado hartreeFock(double R, double Z1, double zeta1, double Z2, double zeta2, bool mostrar) {
    // Expoentes e coeficientes ja normalizados das 3 gaussianas de cada atomo
    double a1[3], a2[3], d1[3], d2[3];
    for (int i = 0; i < 3; i++) {
        a1[i] = A[i] * zeta1 * zeta1;
        a2[i] = A[i] * zeta2 * zeta2;
        d1[i] = D[i] * std::pow(2 * a1[i] / PI, 0.75);
        d2[i] = D[i] * std::pow(2 * a2[i] / PI, 0.75);
    }
    double R2 = R * R;

    // 1) Integrais de 1 eletron: S (sobreposicao) e H (cinetica + atracao dos dois nucleos)
    double S12 = 0, T11 = 0, T12 = 0, T22 = 0, V11A = 0, V12A = 0, V22A = 0, V11B = 0, V12B = 0, V22B = 0;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double rap = a2[j] * R / (a1[i] + a2[j]);       // centro da gaussiana produto
            double rap2 = rap * rap, rbp2 = (R - rap) * (R - rap);
            S12 += sobreposicao(a1[i], a2[j], R2) * d1[i] * d2[j];
            T11 += cinetica(a1[i], a1[j], 0) * d1[i] * d1[j];
            T12 += cinetica(a1[i], a2[j], R2) * d1[i] * d2[j];
            T22 += cinetica(a2[i], a2[j], 0) * d2[i] * d2[j];
            V11A += atracao(a1[i], a1[j], 0, 0, Z1) * d1[i] * d1[j];
            V12A += atracao(a1[i], a2[j], R2, rap2, Z1) * d1[i] * d2[j];
            V22A += atracao(a2[i], a2[j], 0, R2, Z1) * d2[i] * d2[j];
            V11B += atracao(a1[i], a1[j], 0, R2, Z2) * d1[i] * d1[j];
            V12B += atracao(a1[i], a2[j], R2, rbp2, Z2) * d1[i] * d2[j];
            V22B += atracao(a2[i], a2[j], 0, 0, Z2) * d2[i] * d2[j];
        }
    }
    double H[2][2] = {{T11 + V11A + V11B, T12 + V12A + V12B}, {T12 + V12A + V12B, T22 + V22A + V22B}};

    // 2) Integrais de 2 eletrons (mn|ls): repulsao entre as nuvens
    double TT[2][2][2][2] = {};
    double centro[2] = {0, R};
    for (int m = 0; m < 2; m++) for (int n = 0; n < 2; n++)
    for (int l = 0; l < 2; l++) for (int s = 0; s < 2; s++) {
        double soma = 0;
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++) for (int q = 0; q < 3; q++) {
            double am = (m ? a2 : a1)[i], an = (n ? a2 : a1)[j], al = (l ? a2 : a1)[k], as = (s ? a2 : a1)[q];
            double dm = (m ? d2 : d1)[i], dn = (n ? d2 : d1)[j], dl = (l ? d2 : d1)[k], ds = (s ? d2 : d1)[q];
            double P = (am * centro[m] + an * centro[n]) / (am + an);
            double Q = (al * centro[l] + as * centro[s]) / (al + as);
            double RMN = centro[m] - centro[n], RLS = centro[l] - centro[s];
            soma += repulsao(am, an, al, as, RMN * RMN, RLS * RLS, (P - Q) * (P - Q)) * dm * dn * dl * ds;
        }
        TT[m][n][l][s] = soma;
    }

    // 3) Matriz X = S^(-1/2) (ortogonalizacao simetrica): para S 2x2 com 1 na diagonal tem formula fechada
    double sp = 1 / std::sqrt(1 + S12), sm = 1 / std::sqrt(1 - S12);
    double X[2][2] = {{(sp + sm) / 2, (sp - sm) / 2}, {(sp - sm) / 2, (sp + sm) / 2}};

    // 4) Ciclo autoconsistente (SCF)
    double P[2][2] = {};            // matriz densidade: comeca vazia (palpite inicial = so H)
    double E = 1e9, Eantes = 0;   // valores bem diferentes para o laco comecar
    double c[2] = {0, 0};
    int it = 0;
    while (std::fabs(E - Eantes) > 1e-10 && it < 100) {
        it++;
        // Matriz de Fock F = H + G(P): cada eletron sente o nucleo e a nuvem media do outro
        double F[2][2];
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            double G = 0;
            for (int k = 0; k < 2; k++) for (int l = 0; l < 2; l++)
                G += P[k][l] * (TT[i][j][k][l] - 0.5 * TT[i][l][k][j]);
            F[i][j] = H[i][j] + G;
        }
        // Energia eletronica: E = 1/2 soma P (H + F)
        Eantes = E;
        E = 0;
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) E += 0.5 * P[i][j] * (H[i][j] + F[i][j]);

        // F' = X F X, depois achar o menor autovalor da matriz 2x2 simetrica F'
        double Fp[2][2] = {};
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++)
            for (int k = 0; k < 2; k++) for (int l = 0; l < 2; l++) Fp[i][j] += X[k][i] * F[k][l] * X[l][j];
        double theta = (std::fabs(Fp[0][0] - Fp[1][1]) < 1e-12) ? PI / 4
                     : 0.5 * std::atan(2 * Fp[0][1] / (Fp[0][0] - Fp[1][1]));
        double v1[2] = {std::cos(theta), std::sin(theta)}, v2[2] = {-std::sin(theta), std::cos(theta)};
        double e1 = Fp[0][0] * v1[0] * v1[0] + 2 * Fp[0][1] * v1[0] * v1[1] + Fp[1][1] * v1[1] * v1[1];
        double e2 = Fp[0][0] * v2[0] * v2[0] + 2 * Fp[0][1] * v2[0] * v2[1] + Fp[1][1] * v2[1] * v2[1];
        double* v = (e1 < e2) ? v1 : v2;             // orbital de menor energia = ocupado
        // Volta para a base original: C = X C'
        c[0] = X[0][0] * v[0] + X[0][1] * v[1];
        c[1] = X[1][0] * v[0] + X[1][1] * v[1];
        if (c[0] + c[1] < 0) { c[0] = -c[0]; c[1] = -c[1]; }   // sinal global e arbitrario
        // Nova densidade: 2 eletrons no orbital ocupado
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) P[i][j] = 2 * c[i] * c[j];
        if (mostrar) std::cout << "  iteracao " << it << ": E eletronica = " << E << std::endl;
    }

    Resultado res;
    res.energia = E + Z1 * Z2 / R;             // + repulsao entre os nucleos
    res.c1 = c[0];
    res.c2 = c[1];
    double pop1 = P[0][0] + P[0][1] * S12;      // populacao de Mulliken do atomo 1
    res.carga1 = Z1 - pop1;
    res.iteracoes = it;
    return res;
}

int main() {
    std::cout << "H2 em R = 1.4 bohr (zeta = 1.24):" << std::endl;
    Resultado h2 = hartreeFock(1.4, 1, 1.24, 1, 1.24, true);
    std::cout << "  Energia total: " << h2.energia << " hartree (Szabo: -1.1167)" << std::endl;
    std::cout << "  Coeficientes: " << h2.c1 << ", " << h2.c2 << std::endl << std::endl;

    std::cout << "HeH+ em R = 1.4632 bohr (zeta He = 2.0925, zeta H = 1.24):" << std::endl;
    Resultado heh = hartreeFock(1.4632, 2, 2.0925, 1, 1.24, true);
    std::cout << "  Energia total: " << heh.energia << " hartree (Szabo: -2.860662)" << std::endl;
    std::cout << "  Coeficientes: He " << heh.c1 << ", H " << heh.c2 << std::endl;
    std::cout << "  Carga parcial: He " << heh.carga1 << ", H " << 1 - heh.carga1 << std::endl << std::endl;

    // Curva de energia do H2 (comparar com 2 atomos de H em STO-3G: 2 x -0.4666 hartree)
    std::ofstream csv("docs/dados/h2_hf.csv");
    csv << "R_bohr,E_hartree" << std::endl;
    double melhorR = 0, melhorE = 1e9;
    for (double R = 0.6; R <= 8.0; R = R + 0.02) {
        double E = hartreeFock(R, 1, 1.24, 1, 1.24, false).energia;
        csv << R << "," << E << std::endl;
        if (E < melhorE) { melhorE = E; melhorR = R; }
    }
    std::cout << "H2: minimo em R = " << melhorR << " bohr (experimental: 1.40), E = " << melhorE << std::endl;
    std::cout << "H2 em R = 8 bohr: " << hartreeFock(8.0, 1, 1.24, 1, 1.24, false).energia
              << " hartree (deveria ser 2 x H = -0.9332)" << std::endl;
    std::cout << "Curva salva em h2_hf.csv" << std::endl;
    return 0;
}
