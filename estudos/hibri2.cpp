#include <iostream>
#include <random>

int main () {
    std::mt19937 gerador (42); //gerador de numeros aleatorios
    std::uniform_real_distribution<double> sorteio (-1.0, 1.0); //numeros entre -1 e 1

    int total = 1000000;
    int dentro = 0;

    for (int i = 0; i < total; ++i) {
        double x = sorteio(gerador);
        double y = sorteio(gerador);

        if (x*x + y*y <= 1.0) { // o ponto caiu dentro do circulo de raio 1 ou nao?
            ++dentro;
        }
    }
    
    double pi = 4.0 * dentro / total; //area do circulo / area do quadrado
    std::cout << "Pontos dentro do circulo: " << dentro << " de " << total << std::endl;
    std::cout << "Estimativa de pi: " << pi << std::endl;
    return 0;

}