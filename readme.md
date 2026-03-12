# Laser Field Intensity Calibration

A C++ implementation for precise in-situ measurement of laser pulse intensity using strong field ionization, based on the method described by C. Smeenk et al. in Optics Express 19, 9336 (2011).

## Overview

This program calibrates strong laser field intensity by fitting experimental photoelectron momentum distribution data. It uses numerical integration and optimization techniques to determine the peak intensity of a pulsed laser field from measured photoelectron spectra.

## Scientific Background

The temporal-spatial intensity distribution of a pulsed laser is modeled as a Gaussian beam:

```
I = I₀ × w₀²/w(z)² × exp(-ρ²/w(z)²) × f(t)
```

where `f(t) = exp(-4×ln(2)×t²/τ²)` represents the temporal profile.

The program:
1. Reads experimental photoelectron longitudinal momentum distribution
2. Calculates theoretical distributions using ADK ionization rates
3. Minimizes chi-squared difference between experimental and theoretical data
4. Outputs the calibrated peak laser intensity

## Dependencies

### Required Libraries
- **Boost Library** (v1.80.0 or later)
  - Used for numerical integration (quadrature methods)
  - Specifically: `boost/math/quadrature/tanh_sinh.hpp`, `sinh_sinh.hpp`, `gauss_kronrod.hpp`

- **NLopt Library** (v2.7.1 or later)
  - Used for nonlinear optimization
  - Algorithm: COBYLA (Constrained Optimization BY Linear Approximations)

### Compiler
- C++11 compatible compiler (g++ recommended)

## Installation

### 1. Install Dependencies

**Boost:**
```bash
# Download from https://www.boost.org/
# Or use package manager
sudo apt-get install libboost-all-dev  # Ubuntu/Debian
```

**NLopt:**
```bash
# Download from https://nlopt.readthedocs.io/
# Build and install
./configure --prefix=/path/to/install
make
make install
```

### 2. Compilation

Basic compilation:
```bash
g++ -O2 laser_intensity_calibration.cpp -lnlopt -lm -o laser_calibration
```

With custom library paths:
```bash
g++ -std=c++11 -O2 \
    -I$HOME/software/nlopt-2.7.1/usr/local/include \
    -I$HOME/software/boost_1_80_0 \
    laser_intensity_calibration.cpp \
    -L$HOME/software/nlopt-2.7.1/usr/local/lib64 \
    -lnlopt -lm \
    -o laser_calibration
```

## Usage

### Input File Format

The program expects an input file named `expData.txt` in the same directory, containing experimental photoelectron momentum distribution data in two-column format:

```
<momentum_py>  <distribution_value>
-2.0707        0.00137994
-2.0686        0.00137994
...
```

- Column 1: Longitudinal momentum (py) in atomic units
- Column 2: Photoelectron distribution values

### Running the Program

```bash
./laser_calibration
```

The program will:
1. Load experimental data from `expData.txt`
2. Perform optimization to find best-fit parameters
3. Display the calibrated peak laser intensity
4. Generate `fitted_data.txt` with fitted distribution

### Output

**Console output:**
```
started computation at [timestamp]
found minimum at f(x1, x2) = [chi-squared value]
the peak intensity of the laser field is [value] * 10^15 W/cm^2
finished computation at [timestamp]
elapsed time: [seconds]s
```

**Output file (`fitted_data.txt`):**
Two-column format with momentum and fitted distribution values:
```
<momentum_py>  <fitted_distribution>
-2.0707        1.80258e-16
-2.0686        2.01268e-16
...
```

## Algorithm Details

### Physical Parameters (Atomic Units)

The program uses the following laser and atomic parameters:

- `omega`: Central frequency of laser pulse (0.05695 a.u.)
- `sigma`: Width of photoelectron momentum distribution (0.2215289 a.u.)
- `tau`: Pulse duration (4000 / 2.42 a.u.)
- `ip`: Ionization potential (0.5 × 15.76 / 13.6 a.u.)

### Numerical Methods

1. **Integration**: Boost quadrature methods
   - Gauss-Kronrod quadrature for form factor calculation
   - Tanh-sinh quadrature for intensity integration
   - Sinh-sinh quadrature for momentum integration

2. **Optimization**: NLopt COBYLA algorithm
   - Minimizes chi-squared: Σ(x₁ × dN/dpy(py; I₀=x₂) - exp_data)²
   - Constraints: 0 ≤ x₁, x₂ ≤ 1
   - Relative tolerance: 10⁻⁶

3. **Ionization Rate**: ADK (Ammosov-Delone-Krainov) approximation
   - w ∝ I^c₁ × exp(c₂/√I)

### Code Structure

- `FormFactor`: Calculates temporal integration for form factor
- `dNdP2`: Computes 2D momentum distribution dN/dp²
- `dNdPy`: Integrates over px to get longitudinal distribution dN/dpy
- `chiSquared`: Objective function for optimization

## References

C. Smeenk, L. Arissian, B. Zhou, A. Mysyrowicz, D. M. Villeneuve, A. Staudte, and P. B. Corkum, "Precise in-situ measurement of laser pulse intensity using strong field ionization," Optics Express 19, 9336 (2011).

## Author

**Jianfei Tao** (jakiesumrain@163.com)
- Fortran version: November 22, 2020
- C++ version: September 22, 2022

## Notes

- All calculations use atomic units throughout
- Numerical integration uses QUADPACK-based methods from Boost
- The optimization uses principal axis algorithm (COBYLA)
- Typical computation time depends on data size and convergence criteria

## License

Please refer to the original publication for citation requirements when using this method.