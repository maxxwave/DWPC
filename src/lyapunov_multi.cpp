// DWPC - Domain Wall Propagation Code
// Copyright (C) 2019-2026 Razvan-Vasile Ababei and Matt Ellis
// SPDX-License-Identifier: GPL-3.0-or-later
//
// This program is free software: you can redistribute it and/or modify it under the terms of
// the GNU General Public License as published by the Free Software Foundation, either version 3
// of the License, or (at your option) any later version. It is distributed WITHOUT ANY WARRANTY;
// see the file LICENSE for details. If you use DWPC in published work, please cite it as
// described in CITATION.cff.

// Largest Lyapunov exponent of the driven multi-DW system (program = Lyapunov_multi).
//
// Every wire is driven by the same AC spin current of constant amplitude J0, j(t) = J0 sin(2 pi f t),
// that is, the drive of RC_multi and spoken_multi without the input term, at T = 0.
// Benettin method: a reference and a perturbed trajectory are integrated side by side with the
// noise-free RK4 of the multi-DW integrator; once per drive period the distance d between them is
// measured and the perturbed state is pulled back to the distance d0 along the same direction.
// The largest Lyapunov exponent is lambda = sum ln(d / d0) / (number of periods x period).
// Distance in phase space: d^2 = sum_i [ ((x'_i - x_i) / x_s)^2 + (phi'_i - phi_i)^2 ], with
// x_s = sqrt(-a2 / (2 a4)), the position of the pinning minimum.
//
// rc_input keys: J0 (A/m^2), transient (periods discarded, default 200), periods (periods averaged,
//                default 1000), d0 (default 1e-8), strobe (last periods written to strobe.data, default 200)
// Output: lyapunov.data   Nwires J0 lambda (1/ns), lambda over the first and the second half of the periods
//         strobe.data     J0, period, x_i (nm) of every wire at the start of each of the last periods
//                         (stroboscopic section, for the bifurcation diagram)

#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <string>

#include "../hdr/storage.h"
#include "../hdr/calculate.h"
#include "../hdr/euler_integrator.h"
#include "../hdr/input_map.h"

namespace reservoir {

    int lyapunov_multi(){

        input_map_t rc_inputs;
        rc_inputs.read_file("rc_input");
        rc_inputs.print();

        const double J0    = rc_inputs.get<double>("J0", 0.0);
        const int n_trans  = rc_inputs.get<int>("transient", 200);
        const int n_per    = rc_inputs.get<int>("periods", 1000);
        const double d0    = rc_inputs.get<double>("d0", 1e-8);
        const int n_strobe = rc_inputs.get<int>("strobe", 200);

        const int Nw = stor::Nwires;
        integrate::multi_dw::setup(Nw);
        stor::j_dens = 1.0;                       // J0 is given directly in A/m^2
        calculate::ac_current = true;             // j(t) = J0 sin(omega t), as in RC_multi
        for (int k = 0; k < Nw; k++) stor::j_dens_dw[k] = J0;

        // a whole number of time steps per period, so that every period starts at the same phase
        const double period = 1.0 / stor::freq;
        const long steps = std::lround(period / integrate::Dt);
        const double dt = period / double(steps);
        const double xs = (stor::A2 < 0.0 && stor::A4 > 0.0) ? std::sqrt(-stor::A2 / (2.0*stor::A4)) : 50e-9;
        std::cout << "Lyapunov_multi: Nwires = " << Nw << ", J0 = " << J0 << " A/m^2, " << steps
                  << " steps per period (dt = " << dt << " s), x_s = " << xs << " m" << std::endl;

        // reference trajectory: transient
        std::vector<double> x = stor::x_coord, phi = stor::phi_coord;
        double time = 0.0;
        for (int p = 0; p < n_trans; p++)
            for (long s = 0; s < steps; s++)
                integrate::multi_dw::runge_kutta_noT(x, phi, time, dt);

        // perturbed trajectory: distance d0, equal weight on every coordinate
        std::vector<double> xp(Nw), pp(Nw);
        const double e = d0 / std::sqrt(2.0*Nw);
        for (int k = 0; k < Nw; k++) { xp[k] = x[k] + e*xs; pp[k] = phi[k] + e; }
        double tp = time;

        std::ofstream strobe("strobe.data");
        strobe << "# J0(A/m^2) period x_i(nm) of the " << Nw << " wires at the start of the period" << std::endl;
        strobe << std::setprecision(8);

        double sum = 0.0, sum_half = 0.0;
        for (int p = 0; p < n_per; p++){
            for (long s = 0; s < steps; s++){
                integrate::multi_dw::runge_kutta_noT(x, phi, time, dt);
                integrate::multi_dw::runge_kutta_noT(xp, pp, tp, dt);
            }
            double d2 = 0.0;
            for (int k = 0; k < Nw; k++){
                const double dx = (xp[k] - x[k]) / xs, dp = pp[k] - phi[k];
                d2 += dx*dx + dp*dp;
            }
            const double d = std::sqrt(d2);
            if (!(d > 0.0) || !std::isfinite(d)){
                std::cerr << "Lyapunov_multi: distance " << d << " at period " << p << ", stopping" << std::endl;
                return 0;
            }
            sum += std::log(d / d0);
            if (p == n_per/2 - 1) sum_half = sum;
            for (int k = 0; k < Nw; k++){
                xp[k] = x[k] + (xp[k] - x[k]) * d0 / d;
                pp[k] = phi[k] + (pp[k] - phi[k]) * d0 / d;
            }
            if (p >= n_per - n_strobe){
                strobe << J0 << "\t" << p;
                for (int k = 0; k < Nw; k++) strobe << "\t" << x[k]*1e9;
                strobe << std::endl;
            }
        }
        strobe.close();

        const int n1 = n_per/2, n2 = n_per - n_per/2;
        const double lam  = sum / (n_per*period) * 1e-9;              // 1/ns
        const double lam1 = sum_half / (n1*period) * 1e-9;
        const double lam2 = (sum - sum_half) / (n2*period) * 1e-9;

        std::ofstream out("lyapunov.data");
        out << "# Nwires J0(A/m^2) lambda(1/ns) lambda_first_half(1/ns) lambda_second_half(1/ns)" << std::endl;
        out << Nw << "\t" << std::setprecision(6) << J0 << "\t" << lam << "\t" << lam1 << "\t" << lam2 << std::endl;
        out.close();
        std::cout << "lambda = " << lam << " 1/ns (halves: " << lam1 << ", " << lam2 << ")" << std::endl;
        return 1;
    }

}// end of namespace
