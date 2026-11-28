#include "TableFunction.h"

#include <iostream>

using namespace std;

int main() {
    TableFunction lambertw("tables/lambertw_function.dat");
    lambertw.interpolation_model = 5;
    cout << lambertw.map(28.3) << endl;
}