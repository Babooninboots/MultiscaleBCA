#pragma once

class ZBLPotential {
public:
    static double screening_length(int Z1, int Z2);
    static double screening_function(double r_over_a);
    static double potential(int Z1, int Z2, double r);
    static double derivative(int Z1, int Z2, double r);
};
