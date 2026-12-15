#include <iostream>
#include <cmath>

const double PI = 3.14159265358979323846;

// vetor no espaco 3d
struct Vec3 {
    double x, y, z;
};

// distancia do ponto ate a  origem 
double tamanho(Vec3 v) {
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

double psi1s(Vec3 p) {
    double r = tamanho(p);
    return std::exp(-r) / std::sqrt(PI);
}

int main() {
    Vec3 a = {1, 0, 0};
    Vec3 b = {0, 1, 0};
    Vec3 c = {0.6, 0.8, 0};
    Vec3 d = {2, 2, 1};

    std::cout << "psi em a = " << psi1s(a) << std::endl;
    std::cout << "psi em b = " << psi1s(b) << std::endl;
    std::cout << "psi em c = " << psi1s(c) << std::endl;
    std::cout << "psi em d = " << psi1s(d) << "  (r = " << tamanho(d) << ")" << std::endl;
    return 0;
} 
