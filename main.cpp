#include <iostream>
#include "matrix.h"
// #include<array>

int main(){
    double mat[] {4, -2, 4, 2, -2, 10, -2, -7, 4, -2, 8, 4, 2, -7, 4, 7};
    Matrix m(4, 4, mat);
    m.print();
    (m * 2.0).print();
    std::cout<< m; 
}