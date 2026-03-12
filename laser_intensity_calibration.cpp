/*####################################################################################################################################!!
!!                                 Calibration of strong laser field intensity, method adapted from                                   !!
!!                                          C. Smeenk et al, Optics Express 19, 9336 (2011)                                           !!
!!                         "Precise in-situ measurement of laser pulse intensity using strong field ionization"                       !!
!!                                                       ******                                                                       !!
!!                                                Fortran Code written by                                                             !!
!!                                       Jianfei Tao(jakiesumrain@163.com)                                                       !!
!!                                                        on                                                                          !!
!!                                                   Nov. 22 2020                                                                     !!
!!                                                C++ Code written by                                                                 !!
!!                                       Jianfei Tao(jakiesumrain@163.com)                                                       !!
!!                                                        on                                                                          !!
!!                                                   Sept. 22 2022                                                                    !!
!!                                                       ******                                                                       !!
!!                         Numerical integration procedure dqags(...) is borrowed from QUADPACK, and                                  !!
!!                                 Numerical optimization is done with principal axis algorithm.                                      !!
!!                                                       ******                                                                       !!
!!                                                       ******                                                                       !!
!!                    The temporal-spatial intensity distribution of a pulsed laser can be approximatly                               !!
!!                                           expressed by a Gaussian beam as:                                                         !!
!!                                   I = I0 * w0^2 / w(z)^2 * exp(-rho^2 / w(z)^2) * f(t)                                             !!
!!                          f(t) = exp(-4 * log(2) * t^2 / tau^2) is used in the present context.                                     !!
!!                                                       ******                                                                       !!
!!                          Various laser parameters are:                                                                             !!
!!                          omega: central frequency of the laser pulse                                                               !!
!!                          sigma: width of the photoelectron momentum distribution due to quantum effect,                            !!
!!                                 obtained approximately by fitting the electron transverse momentum spectrum                        !!
!!                                 with a Gaussian distribution                                                                       !!
!!                          tau: pulse time duration                                                                                  !!
!!                          aIp: ionization potential of the target atom/molecule                                                     !!
!!                          The experimental photoelectron longitudinal momentum distribution is stored in expData.                   !!
!!                          Ionization rate is approximated by ADK rate w \propto I^c1 exp(c2 / sqrt(I))                              !! 
!!                                      Atomic units are used throughout                                                              !!
!!                                                      ******                                                                        !!
!!                The expression chiSquared = sum(x(1) * dNdpy(py = expData(1); I0 = x(2)) - expData(2))^2 over                       !!
!!                               all experimental points is minimized with respect to x(1:2).                                         !!
!!####################################################################################################################################*/




#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <ctime>
#include <chrono>
#include "./nlopt.hpp"
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/quadrature/sinh_sinh.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
using namespace std;
using namespace boost::math::quadrature;

struct Params {
    const double omega = 0.05695;
    const double sigma = 0.2215289;
    const double tau   = 4000 / 2.42;
    const double ip    = 0.5 * 15.76 / 13.6;
    const double c1    = (1 - 2 / sqrt(2 * ip)) / 2;
    const double c2    = - pow(2 * ip, 1.5) * 2 / 3;

    //const int expDataLength = 1993;
    vector< vector<double> > expData;
};

Params params;

class FormFactor {
    public:
        FormFactor() = default;
        FormFactor(const double & itn) : intnsty(itn) {}

        double tmprlPrfle(const double & t) {
            return exp(-4 * log(2) * pow(t, 2) / pow(params.tau, 2));
        }
        double intgrnd4frmFctr(const double & t) {
            return 1 / pow(intnsty, 2.5) * (intnsty0 * tmprlPrfle(t) + 2 * intnsty) * sqrt(intnsty0 * tmprlPrfle(t) - intnsty);
        }
        double formFactor() {
            double lim;
            double error;
            double res;
            lim = sqrt(- pow(params.tau, 2) / 4 / log(2) * log(intnsty / intnsty0));
            auto intgrnd = [this](const double & t) { return intgrnd4frmFctr(t); };
            res = gauss_kronrod<double, 15>::integrate(intgrnd, -lim, lim, 5, 1e-9, &error);
            return res;
        }
        void setMaxIntnsty(const double & itn0) {
            intnsty0 = itn0;
        }
    private:        
        double intnsty;
        double intnsty0 = 0.0;
};

class dNdP2 {
    public:
        dNdP2() = default;
        dNdP2(const double & pxx, const double & pyy) : px(pxx), py(pyy) {}

        double rateW(const double & intnsty) {
            return pow(intnsty, params.c1) * exp(params.c2 / sqrt(intnsty)); 
        }
        double dNdI(const double & intnsty) {
            FormFactor tmp(intnsty);
            tmp.setMaxIntnsty(intnsty0);
            return rateW(intnsty) * (tmp.formFactor());
        }
        double hIp(const double & intnsty) {
            return 1 / params.sigma / sqrt(M_PI) * exp(- pow(sqrt(pow(px, 2) + pow(py, 2)) - sqrt(intnsty) / params.omega, 2) / pow(params.sigma, 2));
        }
        double intgrnd4dNdp2(const double & intnsty) {
            return dNdI(intnsty) * hIp(intnsty);
        }
        double dNdp2() {
            double a, b, res;
            tanh_sinh<double> integrator;
            a = 0;
            b = intnsty0;
            auto intgrnd = [this](const double & intnsty) { return intgrnd4dNdp2(intnsty); };
            res = integrator.integrate(intgrnd, a, b);
            return res;
        }
        void setMaxIntnsty(const double & itn0) {
            intnsty0 = itn0;
        }
    private:
        double px;
        double py;
        double intnsty0 = 0.0;
};

class dNdPy {
    public:
    dNdPy() = default;

    double intgrnd4dNdpy(const double & pxx) {
        dNdP2 tmp(pxx, py);
        tmp.setMaxIntnsty(intnsty0);
        return tmp.dNdp2();
    }
    double dNdpy(const double & pyy) {
        py = pyy;
        double res;
        sinh_sinh<double> integrator;
        auto intgrnd = [this](const double & pxx) { return intgrnd4dNdpy(pxx); };
        res = integrator.integrate(intgrnd);
        return res;
    }
    void setMaxIntnsty(const double & itn0) {
        intnsty0 = itn0;
    }

    private:
        double py = 0.0;
        double intnsty0 = 0.0;
};

double chiSquared(const vector<double> & x, vector<double> & grad, void * my_func_data) {
    if (!grad.empty()) {}
    double intnsty0, sum, dNdpyAtCenter;
    dNdPy dndpy;
    intnsty0 = x[1] / 100;
    sum = 0.0;
    dndpy.setMaxIntnsty(intnsty0);
    dNdpyAtCenter = dndpy.dNdpy(sqrt(intnsty0) / params.omega);
    /*for (int i = 0; i != params.expDataLength; ++i) {
        sum += pow(x[0] * dndpy.dNdpy(momentum[i]) / dNdpyAtCenter - distr[i], 2)
    }*/
    for (auto & vec : params.expData) {
        sum += pow(x[0] * dndpy.dNdpy(vec[0]) / dNdpyAtCenter - vec[1], 2);
    }
    return sum;
}

double chiSquaredTest(vector<double> x) {
    double intnsty0, sum, dNdpyAtCenter;
    dNdPy dndpy;
    intnsty0 = x[1] / 100;
    sum = 0.0;
    dndpy.setMaxIntnsty(intnsty0);
    dNdpyAtCenter = dndpy.dNdpy(sqrt(intnsty0) / params.omega);
    /*for (int i = 0; i != params.expDataLength; ++i) {
        sum += pow(x[0] * dndpy.dNdpy(momentum[i]) / dNdpyAtCenter - distr[i], 2)
    }*/
    for (auto & vec : params.expData) {
        sum += pow(x[0] * dndpy.dNdpy(vec[0]) / dNdpyAtCenter - vec[1], 2);
    }
    return sum;
}


int main() {
    /*dNdPy dndpy;
    dndpy.setMaxIntnsty(0.007);    
    cout << dndpy.dNdpy(2.) <<endl;*/
    /*ifstream infile("expData.txt");
    double py, py_distr;
    while (infile >> py >> py_distr) {
        vector<double> tmp{py, py_distr};
        params.expData.push_back(tmp);
    }
    vector<double> x(2);
    x[0] = 0.672522;
    x[1] = 0.19579;

    cout << chiSquaredTest(x) << endl;*/
    

    //int expDataLength = 1993;

    auto start = chrono::system_clock::now();
    time_t start_time = chrono::system_clock::to_time_t(start);
    cout << "started computation at " << ctime(&start_time);

    //cout << "hello" << endl;
    ifstream infile("expData.txt");

    double py, py_distr;
    while (infile >> py >> py_distr) {
        vector<double> tmp{py, py_distr};
        params.expData.push_back(tmp);
    }
    //cout << "hello" << endl;
    nlopt::opt opt(nlopt::LN_COBYLA, 2);
    vector<double> lb(2);
    vector<double> ub(2);
    lb[0] = 0;
    lb[1] = 0;
    ub[0] = 1;
    ub[1] = 1;
    opt.set_lower_bounds(lb);
    opt.set_upper_bounds(ub);
    opt.set_min_objective(chiSquared, NULL);
    opt.set_xtol_rel(1e-6);
    vector<double> x(2);
    x[0] = 0.5; x[1] = 0.5;
    double minf;

    //cout << "hello" << endl;

    try {
        nlopt::result result = opt.optimize(x, minf);
        cout << "found minimum at f(" << x[0] << "," << x[1] << ") = "
            << setprecision(10) << minf << endl;
        cout << "the peak intensity of the laser field is " << 2.0 * (x[1]/100.0) / pow(0.169, 2) << " * 10^15 W/cm^2";

        ofstream outfile;
        outfile.open("fitted_data.txt");
        dNdPy dndpy;
        dndpy.setMaxIntnsty(x[1] / 100);
        auto dNdpyAtCenter = dndpy.dNdpy(sqrt(x[1] / 100) / params.omega);
        for (auto & vec : params.expData) {
            outfile << vec[0] << '\t' << x[0] * dndpy.dNdpy(vec[0]) / dNdpyAtCenter << endl;
        }
        outfile.close();
    }
    catch (exception &e) {
        cout << "nlopt failed: " << e.what() << endl;
    }

    auto end = chrono::system_clock::now();
    chrono::duration<double> elapsed_seconds = end - start;
    time_t end_time = chrono::system_clock::to_time_t(end);
    cout << "finished computation at " << ctime(&end_time)
         << "elapsed time: " << elapsed_seconds.count() << "s"
         << endl;    
}
