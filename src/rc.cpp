// DWPC - Domain Wall Propagation Code
// Copyright (C) 2019-2026 Razvan-Vasile Ababei and Matt Ellis
// SPDX-License-Identifier: GPL-3.0-or-later
//
// This program is free software: you can redistribute it and/or modify it under the terms of
// the GNU General Public License as published by the Free Software Foundation, either version 3
// of the License, or (at your option) any later version. It is distributed WITHOUT ANY WARRANTY;
// see the file LICENSE for details. If you use DWPC in published work, please cite it as
// described in CITATION.cff.

// This file is dedicated to simulate the reservoir computing using a nano-strip DW oscillator
// Author: Razvan Ababei & Matt Ellis
// University of Sheffield
// date: 28th Oct, 2019
// This file is a part of DWPC code dedicated to simulate the domain-wall propagation for a range of field inputs aiming to reproduce a neuronal network
//
#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <iomanip>
#include <random>
#include <string>
#include <sstream>

#include "../hdr/storage.h"
#include "../hdr/calculate.h"
#include "../hdr/euler_integrator.h"
#include "../hdr/rc.h"
#include "../hdr/input_map.h"

#include "../hdr/arrays.h"

namespace reservoir{

    std::default_random_engine rng;
    std::uniform_real_distribution<double> rng_dist(0.0,1.0);
    std::uniform_int_distribution<int> rng_int_dist(0,1);
    // input of the multi-wire reservoir (rc_input key input_mode):
    //  field   : V0_mdw[j] = H0 + dH*(0.001+u)*mask   (separate field amplitude per wire)
    //  current : common field amplitude H0 on all wires (may be 0) and a spin-polarised AC current
    //            per wire, j_j(t) = [J0 + dJ*(0.001+u)*mask] sin(omega t)  (A/m^2)
    int input_mode = 0;           // 0 = field, 1 = current
    int mask_uniform = 0;         // rc_input mask_type: binary (+1/-1, default) or uniform (in [-1,1])
    double J0 = 0.0, dJ = 0.0;    // current density offset and input scaling (A/m^2)
    int input_wires = 0;          // rc_input key input_wires: only wires 1..input_wires receive the input;
                                  // the others keep the bare drive J0 (or H0) and feel the input only through the coupling (0 = all wires)
    double cv_best_mse = -1.0, cv_best_accuracy = -1.0;   // held-out (CV) scores of the selected lambda

    std::ofstream outputfile;

    // Define a vector to store the amplitudes of the field
    // Hc defines the centre field amplitude
    double Hc = 1000;
    // dH defines the width of the field amplitude
    double dH = 100;

    // Define the number of neurons alias nodes
    int no_nodes=24;
    //define the time for a
    // In this variable we set the time need for a single discrete input
    double tau=12e-8; //s
    // In this variable we se how long is the time applied for a single node
    double theta=tau/no_nodes;
    // In this vector we store the arrays of outputs
    std::vector <double> s_x;
    // define an array for mask values
    std::vector <double> mask_array(no_nodes,0);

    // we define a variable to store the no of steps needed to be performed on each node
    int long no_steps_per_node=0;
    array_t <1,double> MASK;

    // in this function we generate random number for the mask which can be either -1 or +1
    void mask_values(){
        MASK.assign( 1280*no_nodes, 0.0);
        mask_array.assign( no_nodes, 0);
        for (int n=0; n<no_nodes; n++){
            mask_array[n] =  rng_int_dist(rng)*2.0 - 1.0;
            std::cout<<mask_array[n]<<std::endl;
            for (int j=0; j<1024;j++){
                MASK(n*1280 +j )= (rng_int_dist(rng)*2.0 - 1.0);//*0.1;
            }
        }

    }



    void generate_signal_multi_dw( array_t<2, double> &mask, array_t<2,double> &Signal, std::vector<double> &input_x, const char* file)
    {

        std::ofstream outstream;
        outstream.open(file);

        // we calculate the no of steps needed to be performed per node
        no_steps_per_node=std::round(theta / integrate::Dt);
        std::cout << "Steps per node = " << no_steps_per_node << std::endl;

        double time = 0.0;
        for (int t=0; t<input_x.size(); t++)
        {
            outstream << t << "\t" << input_x[t] << "\t";
            Signal(t,0) = 1.0;

            for (int i=0; i<no_nodes;i++)
            {
                //store the average position of the DW
                double average_position=0.0;

                // recalculate the field
                for( int j = 0; j < stor::Nwires; j++) {
                    double in = (input_wires > 0 && j >= input_wires) ? 0.0 : (0.001 + input_x[t])*mask(j,i);
                    if( input_mode == 1) {
                        stor::V0_mdw[j] = Hc;
                        stor::j_dens_dw[j] = J0 + dJ*in;
                    } else {
                        stor::V0_mdw[j] = Hc + dH*in;
                    }
                }


                // In this loop we average over a time=theta
                for (int j=0; j<no_steps_per_node; j++){
                    integrate::multi_dw::runge_kutta(stor::x_coord, stor::phi_coord, time, integrate::Dt);
                    //average_position+= stor::x_dw*stor::x_dw*1e18;
                    //if (j%100 == 99) outstream << time*1e9 << "\t" << stor::x_dw*1e7 << "\t" << stor::V0 << std::endl;
                }

                // store the position of the domain wall into array of outputs
                //Signal(t,i) = (sqrt(average_position/no_steps_per_node));
                for( int j = 0; j < stor::Nwires; j++)
                    Signal(t,(i+1)+j*no_nodes) = (stor::x_coord[j]/1e-7);

                if ( outstream.is_open() )
                    for( int j = 0; j < stor::Nwires; j++)
                        outstream << Signal(t, i+1 + j*no_nodes) << "\t";
            }
            outstream << std::endl;
        }
        outstream.close();
    }

    void generate_signal( array_t<2,double> &Signal, std::vector<double> &input_x, const char* file)
    {

        std::ofstream outstream;
        outstream.open(file);

        // we calculate the no of steps needed to be performed per node
        no_steps_per_node=std::round(theta / integrate::Dt);
        std::cout << "Steps per node = " << no_steps_per_node << std::endl;

        double time = 0.0;
        for (int t=0; t<input_x.size(); t++)
        {
            //outstream << t << "\t" << input_x[t] << "\t";

            for (int i=0; i<no_nodes;i++)
            {
                //store the average position of the DW
                double average_position=0.0;

                // recalculate the field
                stor::V0 = Hc + dH*(0.001 + input_x[t])*mask_array[i];

                // In this loop we average over a time=theta
                for (int j=0; j<no_steps_per_node; j++){
                    integrate::runge_kutta(time);
                    average_position+= stor::x_dw*stor::x_dw*1e18;
                    //if (j%100 == 99) outstream << time*1e9 << "\t" << stor::x_dw*1e7 << "\t" << stor::V0 << std::endl;
                }

                // store the position of the domain wall into array of outputs
                Signal(t,i) = (sqrt(average_position/no_steps_per_node));
                // Signal(t,i) = (stor::x_dw/1e-7);
                if ( outstream.is_open() )
                    outstream << Signal(t,i) << "\t";
            }
            //outstream << std::endl;
        }
        outstream.close();
    }

        extern "C" {
            extern int dgesv_( int*, int*, double*, int*, int*, double*, int*, int*);
            extern int dgelss_( int*, int*, int*, double*, int*, double*, int*, double*, double*, int*, double*, int*, int*);
        }

    // Ridge regression in the dual form, for more features than twice the number of rows (samples):
    // W^T = S^T (S S^T + lambda^2 I)^-1 Y, which is identical to the primal form
    // W^T = (S^T S + lambda^2 I)^-1 S^T Y, but solves a (rows x rows) system instead of a (features x features) one.
    void linear_regression2_dual( const int Nout, array_t<2,double> &Weights, array_t<2,double> &S, array_t<2,double> &input_y, double regression_factor)
    {
        int n = S.size(0);          // rows (samples)
        int N = S.size(1);          // features
        Weights.assign(Nout, N, 0.0);

        array_t<2,double> K;        // S S^T + lambda^2 I (symmetric, n x n)
        K.assign( n, n, 0.0);
        for( int a = 0; a < n; a++)
            for( int b = a; b < n; b++){
                double sum = 0.0;
                for( int k = 0; k < N; k++) sum += S(a,k) * S(b,k);
                K(a,b) = sum;
                K(b,a) = sum;
            }
        for( int a = 0; a < n; a++) K(a,a) += regression_factor*regression_factor;

        array_t<2,double> A;        // right-hand side Y, stored (Nout x n) so that memory is column-major (n x Nout) for LAPACK
        A.assign( Nout, n, 0.0);
        for( int a = 0; a < n; a++)
            for( int j = 0; j < Nout; j++) A(j,a) = input_y(a,j);

        std::cout << "ridge regression in the dual form: " << n << " x " << n << " system for " << N << " features" << std::endl;
        int NRHS = Nout, LDA = n, LDB = n, INFO, RANK;
        double *SV = new double[n];
        double RCOND = 1e-10;
        int LWORK = 6*n + NRHS;
        double *WORK = new double[LWORK];
        dgelss_( &n, &n, &NRHS, &K(0,0), &LDA, &A(0,0), &LDB, SV, &RCOND, &RANK, WORK, &LWORK, &INFO);

        if( INFO == 0) {
            // W(j,i) = sum_a A(j,a) S(a,i)
            for( int j = 0; j < Nout; j++)
                for( int a = 0; a < n; a++){
                    double c = A(j,a);
                    if( c == 0.0) continue;
                    for( int i = 0; i < N; i++) Weights(j,i) += c * S(a,i);
                }
        } else {
            std::cerr << "Lapack returned INFO != 0: INFO = " << INFO << std::endl;
        }
        delete[] SV;
        delete[] WORK;
    }

    void linear_regression2( const int Nout, array_t<2,double> &Weights, array_t<2,double> &S, array_t<2,double> &input_y, double regression_factor)
    {

        int N = S.size(1);
        // many more features than samples: the dual form gives the same weights much faster
        if( N > 2*S.size(0)) { linear_regression2_dual( Nout, Weights, S, input_y, regression_factor); return; }
        Weights.assign(Nout, N, 0.0);

        array_t<2,double> STS;
        STS.assign( N, N, 0.0);

        array_t<2,double> STY;
        STY.assign( Nout, N, 0.0); // stored (Nout x N) so that memory is column-major (N x Nout) for LAPACK

        // Regularisation param
        double alpha = regression_factor;

        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                STS(i,j) = 0.0;
                for( int k = 0; k < S.size(0); k++) {
                    // Store the transpose
                    STS(i,j) = STS(i,j) + S(k,j) * S(k,i);
                }
            }
            // STS += alpha*I
            STS(i,i) = STS(i,i) + alpha*alpha;
        }

        std::cout<<"StS sizes are .... mxn :"<<"\t"<<STS.size(0)<<"\t"<<STS.size(1)<<std::endl;
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < Nout; j++) {
                STY(j,i) = 0.0;
                for( int k = 0; k < S.size(0); k++) {
                    STY(j,i) = STY(j,i) +  S(k,i) * input_y(k,j);
                }
            }
        }

        int NRHS = Nout;
        int LDA = N;
        int *IPIV = new int[N];
        int LDB = N;
        int INFO;

        double *SV = new double[N];
        double RCOND = 1e-10;
        int RANK;
        double *WORK = new double[6*N];
        int LWORK = 6*N;


        //dgesv_( &N, &NRHS, &STS(0,0), &LDA, IPIV, &STY(0,0), &LDB, &INFO);
        dgelss_( &N, &N, &NRHS, &STS(0,0), &LDA, &STY(0,0), &LDB, SV, &RCOND, &RANK, WORK, &LWORK, &INFO);
        //exit(-1);

        // Check if linear solver has completed correctly
        if( INFO == 0) {
            // Store the result as the transposed weights
            for( int i = 0; i < Nout; i++)
                for (int j = 0; j < N; j++)
                    Weights(i,j) = STY(i,j);
        } else {
            std::cerr << "Lapack returned INFO != 0: INFO = " << INFO << std::endl;
        }

        delete [] IPIV;
        delete [] SV;
        delete [] WORK;

    }

    void linear_regression( const int Nout, array_t<2,double> &Weights, array_t<2,double> &S, array_t<2,double> &input_y, double regression_factor)
    {

        int N = S.size(1);
        Weights.assign(Nout, N, 0.0);

        array_t<2,double> STS;
        STS.assign( N, N, 0.0);

        array_t<2,double> STY;
        STY.assign( Nout, N, 0.0); // stored (Nout x N) so that memory is column-major (N x Nout) for LAPACK

        // Regularisation param
        double alpha = regression_factor;

        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                STS(i,j) = 0.0;
                for( int k = 0; k < S.size(0); k++) {
                    // Store the transpose
                    STS(i,j) = STS(i,j) + S(k,j) * S(k,i);
                }
            }
            // STS += alpha*I
            STS(i,i) = STS(i,i) + alpha*alpha;
        }

        std::cout<<"StS sizes are .... mxn :"<<"\t"<<STS.size(0)<<"\t"<<STS.size(1)<<std::endl;
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < Nout; j++) {
                STY(j,i) = 0.0;
                for( int k = 0; k < S.size(0); k++) {
                    STY(j,i) = STY(j,i) +  S(k,i) * input_y(k,j);
                }
            }
        }

        int NRHS = Nout;
        int LDA = N;
        int *IPIV = new int[N];
        int LDB = N;
        int INFO;

        dgesv_( &N, &NRHS, &STS(0,0), &LDA, IPIV, &STY(0,0), &LDB, &INFO);
        
	//exit(-1);
        // Check if linear solver has completed correctly
        if( INFO == 0) {
            // Store the result as the transposed weights
            for( int i = 0; i < Nout; i++)
                for (int j = 0; j < N; j++)
                    Weights(i,j) = STY(i,j);
        } else {
            std::cerr << "Lapack returned INFO != 0: INFO = " << INFO << std::endl;
        }

        delete [] IPIV;

    }


    void linear_regression( const int Nout, array_t<2,double> &Weights, array_t<2,double> &S, std::vector<double> &input_y)
    {

        int N = S.size(1);
        Weights.assign(Nout, N, 0.0);

        array_t<2,double> STS;
        STS.assign( N, N, 0.0);

        array_t<2,double> STY;
        STY.assign( Nout, N, 0.0); // stored (Nout x N) so that memory is column-major (N x Nout) for LAPACK

        // Regularisation param
        double alpha = 0.001;

        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                for( int k = 0; k < S.size(0); k++) {
                    // Store the transpose
                    STS(i,j) = STS(i,j) + S(k,j) * S(k,i);
                }
            }
            // STS += alpha*I
            STS(i,i) = STS(i,i) + alpha*alpha;
        }

        for (int i = 0; i < N; i++) {
            for (int j = 0; j < Nout; j++) {
                for( int k = 0; k < S.size(0); k++) {
                    STY(j,i) = STY(j,i) + input_y[k] * S(k,i);
                }
            }
        }

        int NRHS = Nout;
        int LDA = N;
        int *IPIV = new int[N];
        int LDB = N;
        int INFO;

        dgesv_( &N, &NRHS, &STS(0,0), &LDA, IPIV, &STY(0,0), &LDB, &INFO);
        //exit(-1);

        // Check if linear solver has completed correctly
        if( INFO == 0) {
            // Store the result as the transposed weights
            for( int i = 0; i < Nout; i++)
                for (int j = 0; j < N; j++)
                    Weights(i,j) = STY(i,j);
        } else {
            std::cerr << "Lapack returned INFO != 0: INFO = " << INFO << std::endl;
        }

        delete [] IPIV;

    }
    int accuracy_spoken(array_t<2,double> &pred, array_t<2,double> &y_vec){
        int Ncorrect=0;
        int Nfail=0;

        // check dimensionality if the arrays
        if (( pred.size(0)!=y_vec.size(0 ))&& ( pred.size(0)!=y_vec.size(0) ) )
        {
            std::cerr<<"Conflict matrix sizes"<<std::endl;

        }
        for ( int i = 0; i < pred.size(0); i++) {
            int pind=0, yind=0;
            double pmax = pred(i,0);
            double ymax = y_vec(i,0);
            for( int j = 1; j < pred.size(1); j++) {
                pind = (pmax < pred(i,j)) ? j : pind;
                pmax = (pmax < pred(i,j)) ? pred(i,j) : pmax;
                yind = (ymax < y_vec(i,j)) ? j : yind;
                ymax = (ymax < y_vec(i,j)) ? y_vec(i,j) : ymax;
            }
            std::cout << i << "  " << yind << "  " << pind << "  " << ymax << "  " << pmax << std::endl;
            Ncorrect += (yind == pind) ? 1 : 0;
        }


        return Ncorrect;

    }

    int accuracy( std::vector<double> pred, std::vector<double> &corr)
    {
        int Ncorrect = 0;
        for( int i = 0; i < corr.size(); i++)
            Ncorrect += ( ((pred[i] > 0.5) ? 1 : 0) == int(corr[i])) ? 1 : 0;

        return Ncorrect;
    }

    void linear_model_spoken( array_t<2,double> &pred, array_t<2,double> &Signal, array_t<2,double> &Weights)
    {
        //std::cout<<"W sizes are  ... m x n:"<<"\t"<<Weights.size(0)<<"\t"<<Weights.size(1)<<std::endl;
        //pred.assign(Signal.size(0), Weights.size(0), 0.0);
        for( int i = 0; i < pred.size(0); i++) {
            for ( int j = 0; j < pred.size(1); j++) {
                pred(i,j) = 0.0;
                for( int k = 0; k < Weights.size(1); k++) {
                    pred(i,j) += Weights(j,k) * Signal(i,k);
                }
            }
        }

    }

    void linear_model( std::vector<double> &pred, array_t<2,double> &Signal, array_t<2,double> &Weights)
    {
        pred.assign(Signal.size(0), 0.0);
        for( int i = 0; i < Signal.size(0); i++) {
            for( int j = 0; j < Weights.size(1); j++) {
                pred[i] += Weights(0,j) * Signal(i,j);
            }
        }
    }

    double batch_training( std::vector<double> &input_x, std::vector<double> &input_y, std::vector<double> &valid_x, std::vector<double> &valid_y)
    {
        //initialize the mask
        mask_values();

        const int Nout = 1;
        array_t<2,double> Signal;
        array_t<2,double> Weights;

        Signal.assign( input_x.size(), no_nodes, 0.0);

        generate_signal( Signal, input_x, "Signal.out");

        linear_regression( Nout, Weights, Signal, input_y);

        std::cout << "Weights = " << std::endl;
        for( int i = 0; i < no_nodes; i++){
            std::cout << Weights(0,i) << std::endl;
        }
        std::vector<double> pred;
        linear_model(pred, Signal, Weights);

        int Ncorrect = accuracy(pred, input_y);

        std::cout << "Number correct = " << Ncorrect << " out of " << input_y.size() << std::endl;

        Signal.assign( valid_x.size(), stor::Nwires*no_nodes, 0.0);

        generate_signal( Signal, valid_x, "Valid_Signal.out");
        pred.clear();
        linear_model( pred, Signal, Weights);

        Ncorrect = accuracy(pred, valid_y);


        std::cout << "Validation: Number correct = " << Ncorrect << " out of " << valid_y.size() << std::endl;
       /* for ( int i = 0; i < valid_x.size(); i++)
            std::cout << i << "\t" << valid_x[i] << "\t" << valid_y[i] << "\t" << pred[i] << "\t" << (( ((pred[i] > 0.5) ? 1 : 0) == int(input_y[i])) ? 1 : 0) << std::endl;

        for ( int i = 0; i < valid_y.size(); i++)
            std::cout << i << "\t" << valid_x[i] << "\t" << valid_y[i] << "\t" << pred[i] << std::endl;
        */
	return Ncorrect;
    }


    // ------------------------------------------------------------------
    // Ridge regression helpers with k-fold cross-validation (CV) of the
    // regularisation parameter. Convention as in linear_regression2:
    // lambda is the "regression factor"; lambda^2 is added to S^T S.
    // ------------------------------------------------------------------

    // P(i,j) = sum_k W(j,k) S(i,k)
    void ridge_predict( array_t<2,double> &P, array_t<2,double> &S, array_t<2,double> &W)
    {
        P.assign( S.size(0), W.size(0), 0.0);
        for( int i = 0; i < S.size(0); i++)
            for( int j = 0; j < W.size(0); j++){
                double sum = 0.0;
                for( int k = 0; k < S.size(1); k++) sum += W(j,k) * S(i,k);
                P(i,j) = sum;
            }
    }

    // one output: class = (P > 0.5); several outputs: class = index of the largest output
    int ridge_ncorrect( array_t<2,double> &P, array_t<2,double> &Y)
    {
        int Ncorrect = 0;
        for( int i = 0; i < P.size(0); i++){
            if( P.size(1) == 1) {
                Ncorrect += ( ((P(i,0) > 0.5) ? 1 : 0) == int(std::round(Y(i,0))) ) ? 1 : 0;
            } else {
                int pind = 0, yind = 0;
                for( int j = 1; j < P.size(1); j++){
                    if( P(i,j) > P(i,pind)) pind = j;
                    if( Y(i,j) > Y(i,yind)) yind = j;
                }
                Ncorrect += (pind == yind) ? 1 : 0;
            }
        }
        return Ncorrect;
    }

    // copy the rows listed in idx
    void take_rows( array_t<2,double> &out, array_t<2,double> &in, std::vector<int> &idx)
    {
        out.assign( idx.size(), in.size(1), 0.0);
        for( int r = 0; r < idx.size(); r++)
            for( int c = 0; c < in.size(1); c++)
                out(r,c) = in(idx[r], c);
    }

    // k-fold CV over a log-spaced grid of lambda. The selected lambda minimises the mean
    // squared error of the readout on the held-out folds (standard criterion for ridge
    // regression); the held-out classification accuracy is reported as well.
    // contiguous = true : folds are consecutive blocks (time series, task 1)
    // contiguous = false: sample i goes to fold i % nfold (data sorted by class, task 2)
    double select_lambda_cv( array_t<2,double> &S, array_t<2,double> &Y, int nfold, bool contiguous,
                             double lambda_min, double lambda_max, int lambda_steps, const char* file)
    {
        const int Ns = S.size(0);
        const int Nout = Y.size(1);
        std::ofstream out(file);
        out << "#lambda\tmean_cv_mse\tmean_cv_accuracy" << std::endl;
        double best_lambda = lambda_min, best_mse = 1e300;
        for( int l = 0; l < lambda_steps; l++){
            double lambda = (lambda_steps > 1) ?
                lambda_min * std::pow( lambda_max/lambda_min, double(l)/double(lambda_steps-1)) : lambda_min;
            int Ncorrect = 0, Ntested = 0;
            double sq = 0.0;
            for( int f = 0; f < nfold; f++){
                std::vector<int> itrain, itest;
                for( int i = 0; i < Ns; i++){
                    int fold = contiguous ? (i * nfold) / Ns : i % nfold;
                    if( fold == f) itest.push_back(i); else itrain.push_back(i);
                }
                array_t<2,double> Str, Ytr, Ste, Yte, W, P;
                take_rows( Str, S, itrain); take_rows( Ytr, Y, itrain);
                take_rows( Ste, S, itest);  take_rows( Yte, Y, itest);
                linear_regression2( Nout, W, Str, Ytr, lambda);
                ridge_predict( P, Ste, W);
                Ncorrect += ridge_ncorrect( P, Yte);
                Ntested  += itest.size();
                for( int i = 0; i < P.size(0); i++)
                    for( int j = 0; j < Nout; j++) sq += (P(i,j) - Yte(i,j))*(P(i,j) - Yte(i,j));
            }
            double mse = sq / double(Ntested);
            double acc = double(Ncorrect) / double(Ntested);
            out << lambda << "\t" << mse << "\t" << acc << std::endl;
            std::cout << "CV: lambda = " << lambda << "\t mean MSE = " << mse << "\t mean accuracy = " << acc << std::endl;
            if( mse < best_mse) { best_mse = mse; best_lambda = lambda; cv_best_accuracy = acc; }
        }
        out.close();
        cv_best_mse = best_mse;
        std::cout << "CV: selected lambda = " << best_lambda << " (mean CV MSE " << best_mse << ")" << std::endl;
        if( lambda_steps > 1 && (best_lambda <= lambda_min*1.000001 || best_lambda >= lambda_max*0.999999))
            std::cout << "CV warning: the selected lambda is at the edge of the grid; widen lambda_min/lambda_max." << std::endl;
        return best_lambda;
    }

    // CV settings, read from rc_input (defaults in brackets):
    // cv_folds [5] (0 = no CV, use 'lambda'), lambda_min [1e-4], lambda_max [1e3], lambda_steps [15]
    int cv_folds = 5;
    double cv_lambda_min = 1e-4, cv_lambda_max = 1e3, cv_fixed_lambda = 1e-3;
    int cv_lambda_steps = 15;
    void read_cv_settings( input_map_t &rc_inputs)
    {
        cv_folds        = rc_inputs.get<int>("cv_folds", 5);
        cv_lambda_min   = rc_inputs.get<double>("lambda_min", 1e-4);
        cv_lambda_max   = rc_inputs.get<double>("lambda_max", 1e3);
        cv_lambda_steps = rc_inputs.get<int>("lambda_steps", 15);
        cv_fixed_lambda = rc_inputs.get<double>("lambda", 1e-3);
        std::cout << "CV folds = " << cv_folds << ", lambda grid = [" << cv_lambda_min << ", "
                  << cv_lambda_max << "] (" << cv_lambda_steps << " values), fixed lambda = " << cv_fixed_lambda << std::endl;
    }

    double multi_dw_batch_training( std::vector<double> &input_x, std::vector<double> &input_y, std::vector<double> &valid_x, std::vector<double> &valid_y)
    {
        //initialize the mask
        array_t<2, double> mdw_mask;
        mdw_mask.assign( stor::Nwires, no_nodes, 0.0);
        std::cout << "Mask : " << std::endl;
        for( int i = 0; i < stor::Nwires; i++) {
            std::cout << "Wire " << i << " | " << std::fixed << std::setprecision(6);
            for (int j=0; j<no_nodes; j++){
                // binary mask, +1 or -1 (as in Sci. Rep. 11, 15587), or uniform in [-1,1] (mask_type=uniform),
                // which is needed when Nv = 1: identical wires with a binary mask give only two distinct responses
                mdw_mask(i,j) = mask_uniform ? (rng_dist(rng)*2.0 - 1.0) : (rng_int_dist(rng)*2.0 - 1.0);
                std::cout << mdw_mask(i,j) << "\t";
            }
            std::cout << std::endl;
        }

        const int Nout = 1;
        array_t<2,double> Signal;
        array_t<2,double> Weights;

        Signal.assign( input_x.size(), 1 + stor::Nwires*no_nodes, 0.0);

generate_signal_multi_dw( mdw_mask, Signal, input_x, "Signal_multi_dw.out");

        // targets as a (Ns x 1) array for the ridge helpers
        array_t<2,double> Ytrain;
        Ytrain.assign( input_y.size(), 1, 0.0);
        for( int i = 0; i < input_y.size(); i++) Ytrain(i,0) = input_y[i];
        // regularisation: k-fold CV on the training set only (contiguous folds: time series)
        double lambda = cv_fixed_lambda;
        if( cv_folds > 1)
            lambda = select_lambda_cv( Signal, Ytrain, cv_folds, true, cv_lambda_min, cv_lambda_max, cv_lambda_steps, "cv_lambda_multi_dw.data");
        linear_regression2( Nout, Weights, Signal, Ytrain, lambda);

        std::cout << "Bias = " << Weights(0,0) << std::endl;
        std::cout << "Weights = " << std::endl;
        for( int j = 0; j < stor::Nwires; j++){
            std::cout << "Wire " << j << " | " << std::fixed << std::setprecision(6);
            for( int i = 0; i < no_nodes; i++){
                std::cout << Weights(0,i+1+j*no_nodes) << "\t";
            }
            std::cout << std::endl;

        }

        std::vector<double> pred;
        linear_model(pred, Signal, Weights);

        int Ncorrect = accuracy(pred, input_y);

        std::cout << "Number correct = " << Ncorrect << " out of " << input_y.size() << std::endl;

        Signal.set_all(0.0); //assign( valid_x.size(), no_nodes, 0.0);

        generate_signal_multi_dw( mdw_mask, Signal, valid_x, "Valid_Signal_multi_dw.out");

        pred.clear();
        linear_model( pred, Signal, Weights);

        Ncorrect = accuracy(pred, valid_y);


        std::cout << "Validation: Number correct = " << Ncorrect << " out of " << valid_y.size() << std::endl;
        std::ofstream outstream;
        outstream.open("accuracy_valid.data");
        for ( int i = 0; i < valid_x.size(); i++)
            outstream << i << "\t" << valid_x[i] << "\t" << valid_y[i] << "\t" << pred[i] << "\t" << (pred[i] > 0.5 ? 1 : 0) << std::endl;
        //(( ((pred[i] > 0.5) ? 1 : 0) == int(input_y[i])) ? 1 : 0) << std::endl;
        /*
           for ( int i = 0; i < valid_y.size(); i++)
           std::cout << i << "\t" << valid_x[i] << "\t" << valid_y[i] << "\t" << pred[i] << std::endl;
           */
        outstream.close();
        return Ncorrect;
    }



    void get_input_data(std::string &filename, std::vector<double> &input_x, std::vector<double> &input_y)
    {
        std::ifstream input (filename.c_str());
        if(input.is_open() ){
            double x = 0.0, y = 0.0;
            while ( input >> x >> y ) {
                input_x.push_back(x);
                input_y.push_back(y);
            }
        }
    }

    // Reads the spectrogram file Signal_in.data: one utterance per line,
    // 1024 spectrogram values (64 bands x 16 time steps, band by band) followed by the digit label.
    // The number of utterances is taken from the file (previously fixed to 2000).
    void read_spectogram( array_t <2,double> &sp_sig, const std::string &fname = "Signal_in.data"){

        std::ifstream file(fname.c_str());
        if(!file) {
            std::cerr<<"Failed to open the spectogram file!"<<std::endl;
        }
        // one utterance per line: its values and, last, the digit (1024 + 1 values for the 64 x 16
        // spectrograms; any other number of values per line is accepted, e.g. MFCC)
        std::vector<double> values;
        std::string line;
        int ncol = 0;
        while( std::getline( file, line)){
            std::istringstream ls( line);
            double v;
            int n = 0;
            while( ls >> v){ values.push_back(v); n++; }
            if( n > 0 && ncol == 0) ncol = n;
        }
        file.close();
        if( ncol == 0) ncol = 1025;
        if( values.size() == 0 || values.size() % ncol != 0)
            std::cerr << "The spectogram file does not contain a whole number of lines of " << ncol << " values!" << std::endl;
        int nrow = values.size() / ncol;
        sp_sig.assign( nrow, ncol, 0.0 );
        for (int i=0; i<nrow; i++)
            for (int j=0; j<ncol; j++)
                sp_sig(i,j) = values[i*ncol + j];
        std::cout<<"Sizes of the matrix sp_sig ........."<<sp_sig.size(0)<<"\t"<<sp_sig.size(1)<<std::endl;
    }

    void get_signal_digit(array_t<2,double> &sp_sig, array_t <2,double> &Xij){
        int no_steps_per_node=std::round(theta / integrate::Dt);
        Xij.assign(sp_sig.size(0), 1024, 0.0);
        int time_steps=16;
        double time=0.0;
        std::ofstream file_proc;
        file_proc.open("Processed_spoken_signal.txt");
        if(!file_proc) std::cerr<<"Failed to open output file"<<std::endl;
        //////////////////// TODO: This part of the simulation can be paralelized ///////////////
        for (int i=0; i<Xij.size(0); i++){
            stor::x_dw=0.0, time=0.0;

            //for (int k =0; k<64; k++){
            for (int k =0; k<1024; k++){
                double avr_pos=0.0;

                //loop over the time intervals
                //for (int n=1; n<=time_steps; n++){

                //avr_pos+=sp_sig(i,k*16+n-1);

                //stor::V0 = Hc + dH*sp_sig(i,k*16+n-1); //*MASK(1024*n+k);
                stor::V0 = Hc + dH*sp_sig(i,k); //*MASK(1024*n+k);
                //std::cout<<"V0 is ................="<<stor::V0<<"\t"<<"spoken signal"<<sp_sig(i,64*(n-1)+n-1)<<std::endl;

                for (int t=0; t<no_steps_per_node; t++){

                    integrate::runge_kutta(time);
                    avr_pos += stor::x_dw*stor::x_dw*1e18;
                }
                //}
                //Xij(i,k) = sqrt(avr_pos / (time_steps*no_steps_per_node));
                //Xij(i,k) = (stor::x_dw*stor::x_dw/time_steps)*1e18;
                Xij(i,k) = sqrt(avr_pos)/time_steps;

            }

        }
        for (int i=0; i<Xij.size(0); i++){
            for(int j=0; j<Xij.size(1); j++){
                file_proc<<Xij(i,j)<<"\t";
            }
            file_proc<<"\n";
        }
        }

        double MSE( array_t<2,double> &pred, array_t<2,double> &desired)
        {
            double error = 0.0;
            for( int i = 0; i < pred.size(0); i++){
                for( int j = 0; j < pred.size(1); j++){
                    error += 0.5*( pred(i,j) - desired(i,j))*( pred(i,j) - desired(i,j));
                }
            }
            return error/double(pred.size(0));
        }


        int spoken_standardize = 1;    // rc_input key standardize: z-score every feature on the training set before ridge
        int spoken_save_inputs = 0;    // rc_input key save_states: also write the masked node inputs (Spoken_inputs.out)

        // Training rows of the spoken-digit split: for every digit, within each block of split_block
        // consecutive utterances of that digit, the first half trains (the same rule as spoken_readout).
        std::vector<char> spoken_train_rows( array_t<2,double> &sp_sig, int split_block)
        {
            const int lab = sp_sig.size(1) - 1;
            std::vector<char> tr( sp_sig.size(0), 0);
            std::vector<int> count(10, 0);
            for (int i = 0; i < sp_sig.size(0); i++){
                int d = int(sp_sig(i,lab));
                tr[i] = ((count[d] % split_block) < split_block/2) ? 1 : 0;
                count[d]++;
            }
            return tr;
        }

        // Spoken-digit training with an independent test set.
        // Split (as split.sh / Sci. Rep. 11, 15587): for every digit, within each block of
        // 'split_block' consecutive utterances of that digit (50 per speaker in FSDD), the first
        // half goes to the training set and the second half to the test set.
        // The ridge parameter is selected by k-fold CV on the training set only.
        // Readout of the spoken-digit task: features Xij (one row per utterance), labels in column 1024
        // of sp_sig. Bias + features, one-hot targets, training/test split by split_block, lambda by
        // CV on the training set (or regression_factor if cv_folds < 2), ten outputs, winner takes all.
        // Returns the number of correct test utterances; Ntest and the lambda used are returned too.
        int spoken_readout( array_t<2,double> &Xij, array_t<2,double> &sp_sig, double regression_factor, int split_block,
                            int &Ntest, int &Ntrain, int &Ntrain_ok, double &lambda)
        {
            const int Nsamples = sp_sig.size(0);
            const int lab = sp_sig.size(1) - 1;
            array_t<2,double> S, Y;
            S.assign( Nsamples, Xij.size(1) + 1, 0.0);
            Y.assign( Nsamples, 10, 0.0);
            for (int i = 0; i < Nsamples; i++){
                S(i,0) = 1.0;
                for( int k = 0; k < Xij.size(1); k++) S(i,k+1) = Xij(i,k);
                Y(i, int(sp_sig(i,lab))) = 1.0;
            }
            std::vector<int> itrain, itest;
            std::vector<int> count(10, 0);
            for (int i = 0; i < Nsamples; i++){
                int d = int(sp_sig(i,lab));
                if( (count[d] % split_block) < split_block/2) itrain.push_back(i); else itest.push_back(i);
                count[d]++;
            }
            std::cout << "Training utterances = " << itrain.size() << ", test utterances = " << itest.size() << std::endl;
            if( spoken_standardize){     // z-score every feature with its mean and std over the training utterances
                for( int k = 1; k < S.size(1); k++){
                    double m = 0.0, m2 = 0.0;
                    for( int i : itrain){ m += S(i,k); m2 += S(i,k)*S(i,k); }
                    m /= itrain.size();
                    double sd = std::sqrt( std::max( m2/itrain.size() - m*m, 0.0));
                    if( sd < 1e-30) sd = 1.0;
                    for( int i = 0; i < Nsamples; i++) S(i,k) = (S(i,k) - m)/sd;
                }
                std::cout << "Features standardised on the training set" << std::endl;
            }
            array_t<2,double> Str, Ytr, Ste, Yte, Weights, Ptr, Pte;
            take_rows( Str, S, itrain); take_rows( Ytr, Y, itrain);
            take_rows( Ste, S, itest);  take_rows( Yte, Y, itest);
            lambda = regression_factor;
            if( cv_folds > 1)
                lambda = select_lambda_cv( Str, Ytr, cv_folds, false, cv_lambda_min, cv_lambda_max, cv_lambda_steps, "cv_lambda_spoken.data");
            std::cout << "Starting training now (lambda = " << lambda << ") ....." << std::endl;
            linear_regression2( 10, Weights, Str, Ytr, lambda);
            ridge_predict( Ptr, Str, Weights);
            ridge_predict( Pte, Ste, Weights);
            Ntrain_ok = ridge_ncorrect( Ptr, Ytr);
            int Ntest_ok = ridge_ncorrect( Pte, Yte);
            // digit and predicted digit (largest of the ten outputs) of every test utterance; the utterance
            // is its line in the input file (1, 2, ...), so the speaker can be found from the file order
            std::ofstream pr("spoken_predictions.data");
            pr << "#utterance\tdigit\tpredicted" << std::endl;
            for( int i = 0; i < Pte.size(0); i++){
                int pind = 0;
                for( int j = 1; j < Pte.size(1); j++) if( Pte(i,j) > Pte(i,pind)) pind = j;
                pr << itest[i] + 1 << "\t" << int(sp_sig(itest[i],lab)) << "\t" << pind << "\n";
            }
            pr.close();
            Ntrain = itrain.size();
            Ntest = itest.size();
            std::cout << "Training: " << Ntrain_ok << " correct out of " << Ntrain << std::endl;
            std::cout << "Test:     " << Ntest_ok  << " correct out of " << Ntest  << std::endl;
            return Ntest_ok;
        }

        double spoken_training(double &regression_factor, int split_block){

            array_t<2, double> sp_sig;
            read_spectogram(sp_sig);

            const int Nsamples = sp_sig.size(0);
            array_t<2,double> Xij;
            get_signal_digit(sp_sig, Xij);
            std::cout << " Reservoir states done" << std::endl;

            // features + bias column, one-hot targets
            array_t<2,double> S, Y;
            S.assign( Nsamples, Xij.size(1) + 1, 0.0);
            Y.assign( Nsamples, 10, 0.0);
            for (int i = 0; i < Nsamples; i++){
                S(i,0) = 1.0;
                for( int k = 0; k < Xij.size(1); k++) S(i,k+1) = Xij(i,k);
                Y(i, int(sp_sig(i,1024))) = 1.0;
            }

            std::vector<int> itrain, itest;
            std::vector<int> count(10, 0);
            for (int i = 0; i < Nsamples; i++){
                int d = int(sp_sig(i,1024));
                if( (count[d] % split_block) < split_block/2) itrain.push_back(i); else itest.push_back(i);
                count[d]++;
            }
            std::cout << "Training utterances = " << itrain.size() << ", test utterances = " << itest.size() << std::endl;

            array_t<2,double> Str, Ytr, Ste, Yte, Weights, Ptr, Pte;
            take_rows( Str, S, itrain); take_rows( Ytr, Y, itrain);
            take_rows( Ste, S, itest);  take_rows( Yte, Y, itest);

            double lambda = regression_factor;
            if( cv_folds > 1)
                lambda = select_lambda_cv( Str, Ytr, cv_folds, false, cv_lambda_min, cv_lambda_max, cv_lambda_steps, "cv_lambda_spoken.data");

            std::cout << "Starting training now (lambda = " << lambda << ") ....." << std::endl;
            linear_regression2( 10, Weights, Str, Ytr, lambda);

            ridge_predict( Ptr, Str, Weights);
            ridge_predict( Pte, Ste, Weights);
            int Ntrain_ok = ridge_ncorrect( Ptr, Ytr);
            int Ntest_ok  = ridge_ncorrect( Pte, Yte);
            std::cout << "Training: " << Ntrain_ok << " correct out of " << itrain.size() << std::endl;
            std::cout << "Test:     " << Ntest_ok  << " correct out of " << itest.size()  << std::endl;

            std::ofstream res("spoken_result.data");
            res << "#H0\tdH\ttheta\tlambda\tNtrain\tcorrect_train\tNtest\tcorrect_test\taccuracy_test" << std::endl;
            res << Hc << "\t" << dH << "\t" << theta << "\t" << lambda << "\t" << itrain.size() << "\t" << Ntrain_ok << "\t"
                << itest.size() << "\t" << Ntest_ok << "\t" << Ntest_ok/double(itest.size()) << std::endl;
            res.close();
            return Ntest_ok;
        }

        // Multi-wire spoken-digit recognition with current input (program=spoken_multi).
        // The 1024 values of an utterance (64 frequency bands x 16 time steps, band by band) are split
        // into Nwires consecutive segments of Nv = 1024/Nwires values, which drive the wires at the same
        // time: during interval k, wire j carries j_j(t) = [J0 + dJ*(0.001 + s_{j*Nv+k})] sin(omega t).
        // There is no input mask. Before every utterance the walls go back to their initial positions
        // and angles, and the drive starts again at phase zero. Feature of interval k on wire j
        // (rc_input key feature):
        //   rms_displacement [default]: rms of x_j - x_j(start) over the interval (nm)
        //   rms_position: rms of x_j over the interval (nm), as in the single-wire task
        //   end_position: x_j at the end of the interval (nm), as in RC_multi
        void get_signal_digit_multi( array_t<2,double> &sp_sig, array_t<2,double> &X, int feature)
        {
            const int Nw = stor::Nwires;
            const int Nv = no_nodes;
            no_steps_per_node = std::round(theta / integrate::Dt);
            std::cout << "Steps per node = " << no_steps_per_node << std::endl;
            std::vector<double> x_start = stor::x_coord, phi_start = stor::phi_coord;
            std::vector<double> acc( Nw, 0.0);
            X.assign( sp_sig.size(0), Nw*Nv, 0.0);
            for( int u = 0; u < sp_sig.size(0); u++){
                stor::x_coord = x_start;
                stor::phi_coord = phi_start;
                double time = 0.0;
                for( int k = 0; k < Nv; k++){
                    for( int j = 0; j < Nw; j++){
                        stor::V0_mdw[j] = Hc;
                        stor::j_dens_dw[j] = J0 + dJ*(0.001 + sp_sig(u, j*Nv + k));
                        acc[j] = 0.0;
                    }
                    for( int t = 0; t < no_steps_per_node; t++){
                        integrate::multi_dw::runge_kutta( stor::x_coord, stor::phi_coord, time, integrate::Dt);
                        for( int j = 0; j < Nw; j++){
                            double d = (feature == 1) ? stor::x_coord[j] : stor::x_coord[j] - x_start[j];
                            acc[j] += d*d;
                        }
                    }
                    for( int j = 0; j < Nw; j++)
                        X(u, j*Nv + k) = (feature == 2) ? stor::x_coord[j]*1e9 : std::sqrt(acc[j]/no_steps_per_node)*1e9;
                }
                if( u % 100 == 99) std::cout << "utterance " << u+1 << " of " << sp_sig.size(0) << std::endl;
            }
        }

        // Masked input, time step by time step (rc_input key input=mask). At time step t the Nb band
        // values of the utterance, standardised per band (z) on the utterances flagged in train, are mixed by a
        // random binary mask M (+1/-1, from the seed) into Nq = Nwires*Nv node inputs
        //   u_q(t) = sum_b M_bq z_b(t) / sqrt(Nb),
        // and every node input is mapped to [0,1] with its mean and standard deviation on the same
        // utterances: u'_q = 0.5 + (u_q - mean_q)/(6 std_q), clipped to [0,1]. Node k of wire j at step t carries
        // j(t) = [J0 + dJ*(0.001 + u'_{j*Nv+k}(t))] sin(omega t) for theta. As in the sequential input, the
        // walls go back to their initial positions before every utterance. Features: every node at every
        // time step (Nt*Nwires*Nv), with the same definitions (feature key) as get_signal_digit_multi.
        void get_signal_digit_mask( array_t<2,double> &sp_sig, array_t<2,double> &X, int feature, int Nb, int Nt,
                                    const std::vector<char> &train)
        {
            const int Nw = stor::Nwires, Nv = no_nodes, Nq = Nw*Nv, Nu = sp_sig.size(0);
            no_steps_per_node = std::round(theta / integrate::Dt);
            std::cout << "Masked input: " << Nb << " bands x " << Nt << " steps, " << Nq << " nodes per step, steps per node = "
                      << no_steps_per_node << std::endl;
            // per-band mean and standard deviation over the training utterances
            std::vector<double> bm(Nb, 0.0), bs(Nb, 0.0);
            double ntr = 0.0;
            for( int u = 0; u < Nu; u++) if( train[u]){
                ntr += 1.0;
                for( int b = 0; b < Nb; b++) for( int t = 0; t < Nt; t++){ double v = sp_sig(u, b*Nt + t); bm[b] += v; bs[b] += v*v; }
            }
            for( int b = 0; b < Nb; b++){
                bm[b] /= ntr*Nt;
                bs[b] = std::sqrt( std::max( bs[b]/(ntr*Nt) - bm[b]*bm[b], 1e-30));
            }
            // random binary mask
            std::bernoulli_distribution coin(0.5);
            std::vector<double> M( Nb*Nq);
            for( auto &m : M) m = coin(rng) ? 1.0 : -1.0;
            // masked node inputs U(u, t*Nq + q)
            array_t<2,double> U;
            U.assign( Nu, Nt*Nq, 0.0);
            for( int u = 0; u < Nu; u++) for( int t = 0; t < Nt; t++) for( int q = 0; q < Nq; q++){
                double a = 0.0;
                for( int b = 0; b < Nb; b++) a += M[b*Nq + q]*(sp_sig(u, b*Nt + t) - bm[b])/bs[b];
                U(u, t*Nq + q) = a/std::sqrt( double(Nb));
            }
            // every node input to [0,1], with its mean and std over the training utterances
            for( int q = 0; q < Nq; q++){
                double m = 0.0, m2 = 0.0, n = 0.0;
                for( int u = 0; u < Nu; u++) if( train[u]) for( int t = 0; t < Nt; t++){ double v = U(u, t*Nq + q); m += v; m2 += v*v; n += 1.0; }
                m /= n;
                double sd = std::sqrt( std::max( m2/n - m*m, 1e-30));
                for( int u = 0; u < Nu; u++) for( int t = 0; t < Nt; t++)
                    U(u, t*Nq + q) = std::min( 1.0, std::max( 0.0, 0.5 + (U(u, t*Nq + q) - m)/(6.0*sd)));
            }
            if( spoken_save_inputs){       // node inputs in [0,1], same columns as Spoken_states.out, then the digit
                std::ofstream ui("Spoken_inputs.out");
                for( int u = 0; u < Nu; u++){
                    for( int c = 0; c < Nt*Nq; c++) ui << U(u,c) << " ";
                    ui << sp_sig(u, sp_sig.size(1)-1) << "\n";
                }
            }
            std::vector<double> x_start = stor::x_coord, phi_start = stor::phi_coord;
            std::vector<double> acc( Nw, 0.0);
            X.assign( Nu, Nt*Nq, 0.0);
            for( int u = 0; u < Nu; u++){
                stor::x_coord = x_start;
                stor::phi_coord = phi_start;
                double time = 0.0;
                for( int t = 0; t < Nt; t++) for( int k = 0; k < Nv; k++){
                    for( int j = 0; j < Nw; j++){
                        stor::V0_mdw[j] = Hc;
                        stor::j_dens_dw[j] = (input_wires > 0 && j >= input_wires) ? J0 : J0 + dJ*(0.001 + U(u, t*Nq + j*Nv + k));
                        acc[j] = 0.0;
                    }
                    for( int s = 0; s < no_steps_per_node; s++){
                        integrate::multi_dw::runge_kutta( stor::x_coord, stor::phi_coord, time, integrate::Dt);
                        for( int j = 0; j < Nw; j++){
                            double d = (feature == 1) ? stor::x_coord[j] : stor::x_coord[j] - x_start[j];
                            acc[j] += d*d;
                        }
                    }
                    for( int j = 0; j < Nw; j++)
                        X(u, t*Nq + j*Nv + k) = (feature == 2) ? stor::x_coord[j]*1e9 : std::sqrt(acc[j]/no_steps_per_node)*1e9;
                }
                if( u % 100 == 99) std::cout << "utterance " << u+1 << " of " << Nu << std::endl;
            }
        }

        int run_spoken_multi()
        {
            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();
            int seed = rc_inputs.get<int>("seed", 1);
            rng.seed(seed);
            Hc = rc_inputs.get<double>("H0", 0.0);
            J0 = rc_inputs.get<double>("J0", 0.0);
            dJ = rc_inputs.get<double>("dJ", 0.0);
            theta = rc_inputs.get<double>("theta", 0.5e-9);
            int split_block = rc_inputs.get<int>("split_block", 50);
            std::string fname = rc_inputs.get<std::string>("file", "Signal_in.data");
            std::string fstr = rc_inputs.get<std::string>("feature", "rms_displacement");
            int feature = (fstr.compare("rms_position") == 0) ? 1 : ((fstr.compare("end_position") == 0) ? 2 : 0);
            int save_states = rc_inputs.get<int>("save_states", 0);
            std::string istr = rc_inputs.get<std::string>("input", "sequential");
            int mask_mode = (istr.compare("mask") == 0) ? 1 : 0;
            int Nb = rc_inputs.get<int>("bands", 64);
            int Nt = rc_inputs.get<int>("steps", 16);
            spoken_standardize = rc_inputs.get<int>("standardize", 1);
            spoken_save_inputs = save_states;
            read_cv_settings( rc_inputs);
            input_wires = rc_inputs.get<int>("input_wires", 0);
            if( input_wires > 0) std::cout << "Input only in wires 1.." << input_wires << " of " << stor::Nwires << std::endl;
            int readout_subsets = rc_inputs.get<int>("readout_subsets", 0);

            input_mode = 1;
            stor::j_dens = 1.0;                  // J0 and dJ are given directly in A/m^2
            calculate::ac_current = true;
            if( stor::Nwires == 1) integrate::multi_dw::setup( 1);
            if( mask_mode){
                no_nodes = rc_inputs.get<int>("Nv", 16);          // nodes per wire per time step
                tau = Nt*no_nodes*theta;
            }
            else{
                if( 1024 % stor::Nwires != 0){
                    std::cerr << "spoken_multi: Nwires must divide 1024 (1, 2, 4, 8, 16, ...)" << std::endl;
                    return 0;
                }
                no_nodes = 1024 / stor::Nwires;
                tau = no_nodes*theta;
            }
            std::cout << "Number of wires = " << stor::Nwires << ", nodes per wire = " << no_nodes << ", theta = " << theta
                      << " s, one utterance = " << tau << " s" << std::endl;
            std::cout << "J0 = " << J0 << " A/m^2, dJ = " << dJ << " A/m^2, feature = "
                      << (feature == 1 ? "rms_position" : (feature == 2 ? "end_position" : "rms_displacement")) << std::endl;

            std::cout << "Input = " << (mask_mode ? "mask (time step by time step)" : "sequential (no mask)")
                      << ", standardize = " << spoken_standardize << std::endl;
            array_t<2,double> sp_sig, X;
            read_spectogram( sp_sig, fname);
            // the input statistics (band means and stds, node input ranges) use all utterances: they set
            // the input scaling, use no labels, and so do not depend on the training/test split
            if( mask_mode) get_signal_digit_mask( sp_sig, X, feature, Nb, Nt, std::vector<char>( sp_sig.size(0), 1));
            else           get_signal_digit_multi( sp_sig, X, feature);
            std::cout << " Reservoir states done" << std::endl;
            if( save_states){
                std::ofstream st("Spoken_states.out");
                for( int i = 0; i < X.size(0); i++){
                    for( int k = 0; k < X.size(1); k++) st << X(i,k) << " ";
                    st << sp_sig(i, sp_sig.size(1)-1) << "\n";
                }
            }

            int Ntest = 0, Ntrain = 0, Ntrain_ok = 0;
            double lambda = cv_fixed_lambda;
            int Ntest_ok = spoken_readout( X, sp_sig, cv_fixed_lambda, split_block, Ntest, Ntrain, Ntrain_ok, lambda);

            // same columns as RC_multi (collect_rc.sh), mask = none
            std::ofstream res("rc_multi_result.data");
            res << "#Nwires\tNv\ttheta\tinput_mode\tH0\tdH\tJ0\tdJ\tT\tseparation\tcoupling\tmask\tseed\tNcorrect_test\tNtest\taccuracy_test\tcv_mse\tcv_accuracy" << std::endl;
            res << stor::Nwires << "\t" << no_nodes << "\t" << theta << "\tcurrent\t" << Hc << "\t" << 0 << "\t" << J0 << "\t" << dJ << "\t"
                << stor::T0 << "\t" << stor::rij << "\t" << stor::use_DW_coupling << "\t" << (mask_mode ? "binary" : "none") << "\t" << seed << "\t" << Ntest_ok << "\t"
                << Ntest << "\t" << Ntest_ok/double(Ntest) << "\t" << cv_best_mse << "\t" << cv_best_accuracy << std::endl;
            res.close();
            if( mask_mode && readout_subsets){
                // the same states, read out only at some time steps: every 8 steps (8, 16) and the last step (16)
                const int Nq = X.size(1)/Nt;
                std::ofstream sub("spoken_readout_subsets.data");
                sub << "#every\tfeatures\tNtest\tcorrect_test\taccuracy_test\tcv_accuracy" << std::endl;
                for( int every : {8, Nt}){
                    int nsel = Nt/every;
                    array_t<2,double> Xs;
                    Xs.assign( X.size(0), nsel*Nq, 0.0);
                    for( int u = 0; u < X.size(0); u++) for( int m = 0; m < nsel; m++){
                        int t = (m + 1)*every - 1;
                        for( int q = 0; q < Nq; q++) Xs(u, m*Nq + q) = X(u, t*Nq + q);
                    }
                    int nte = 0, ntr = 0, ntr_ok = 0; double lam = cv_fixed_lambda;
                    int ok = spoken_readout( Xs, sp_sig, cv_fixed_lambda, split_block, nte, ntr, ntr_ok, lam);
                    sub << every << "\t" << nsel*Nq << "\t" << nte << "\t" << ok << "\t" << ok/double(nte) << "\t" << cv_best_accuracy << std::endl;
                    std::cout << "Readout every " << every << " steps: test accuracy " << ok/double(nte) << std::endl;
                }
                sub.close();
            }
            std::ofstream sres("spoken_result.data");
            sres << "#Nwires\tNv\ttheta\tJ0\tdJ\tlambda\tNtrain\tcorrect_train\tNtest\tcorrect_test\taccuracy_test" << std::endl;
            sres << stor::Nwires << "\t" << no_nodes << "\t" << theta << "\t" << J0 << "\t" << dJ << "\t" << lambda << "\t" << Ntrain << "\t"
                 << Ntrain_ok << "\t" << Ntest << "\t" << Ntest_ok << "\t" << Ntest_ok/double(Ntest) << std::endl;
            sres.close();
            return 1;
        }

        int run_spoken_recognition(){

            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();
            int seed = rc_inputs.get<int>("seed");
            rng.seed(seed);
            Hc = rc_inputs.get<double>("H0");
            dH = rc_inputs.get<double>("dH");
            no_nodes = rc_inputs.get<int>("Nv");
            tau = rc_inputs.get<double>("T");
            theta = tau/no_nodes;
            double regression_factor = rc_inputs.get<double>("lambda");
            int split_block = rc_inputs.get<int>("split_block", 50);
            read_cv_settings( rc_inputs);

            std::cout << "tau = " << tau << std::endl;
            std::cout << "theta = " << theta << std::endl;
            std::cout << "Number of nodes = " << no_nodes << std::endl;
            std::cout << "Regression factor, lambda = "<<regression_factor << std::endl;

            spoken_training(regression_factor, split_block);
            return 0;
        }

        int run()
        {
            std::vector<double> input_x;
            std::vector<double> input_y;

            // Input is read and stored in a map class
            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");

            // Print out the input values that have been recognised
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();

            Hc = rc_inputs.get<double>("H0");
            dH = rc_inputs.get<double>("dH");
            int seed = rc_inputs.get<int>("seed");
            rng.seed(seed);


            //Hc = rc_inputs.get<double>("H0");
            //dH = rc_inputs.get<double>("dH");
            no_nodes = rc_inputs.get<int>("Nv");
            tau = rc_inputs.get<double>("T");
            theta = tau/no_nodes;

            std::cout << "tau = " << tau << std::endl;
            std::cout << "theta = " << theta << std::endl;
            std::cout << "Number of nodes = " << no_nodes << std::endl;

            // Access input values through get function with type template
            std::string filename = rc_inputs.get<std::string>("file", "sine_square_init");
            reservoir::get_input_data(filename, input_x, input_y);

            std::vector<double> x_train, y_train, x_valid, y_valid;
            for( int i = 0; i < input_x.size()/2; i++) {
                x_train.push_back(input_x[i]);
                y_train.push_back(input_y[i]);
                x_valid.push_back(input_x[i + input_x.size()/2]);
                y_valid.push_back(input_y[i + input_x.size()/2]);
            }



            double lr = rc_inputs.get<double>("lr"); // input learning rate
            double la = rc_inputs.get<double>("la"); // input learning momentum
            int Nepoch = rc_inputs.get<double>("Ne"); // input number of epochs

            
            // In this section we calculate the success rate for a range of Hc and dH
            std::ofstream field_map_data;
            field_map_data.open("field_map.data");
            field_map_data<<"#"<<"HC"<<"\t"<<"dH"<<"\t" <<"N correct"<<std::endl;
	    /*

	    double rate_succ=0.0;
            for (int i=0; i<=50; i++)
            {
            Hc=i*50+100;
            for (int j=1; j<=i;j++)
            {
            dH=50*j;
            rate_succ=batch_training(x_train, y_train, x_valid, y_valid);
            field_map_data<< Hc<<"\t"<<dH<<"\t"<<rate_succ<<"\t"<<std::endl;
            }
            }*/
	    
	    field_map_data<<batch_training(x_train, y_train, x_valid,y_valid)<<std::endl;
            field_map_data.close();
            

            //reservoir::training(lr, la, Nepoch, x_train, y_train);
            //reservoir::classification(x_valid, y_valid);

            return 1;
        }




        // Multi-wire RC on the sine/square task (program=RC_multi).
        // Same input data and 50/50 split as run(); uses multi_dw_batch_training
        // with a binary mask per wire and CV-selected ridge parameter.
        int run_multi()
        {
            std::vector<double> input_x;
            std::vector<double> input_y;

            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();

            Hc = rc_inputs.get<double>("H0");
            dH = rc_inputs.get<double>("dH");
            int seed = rc_inputs.get<int>("seed");
            rng.seed(seed);
            no_nodes = rc_inputs.get<int>("Nv");
            tau = rc_inputs.get<double>("T");
            theta = tau/no_nodes;
            read_cv_settings( rc_inputs);
            input_wires = rc_inputs.get<int>("input_wires", 0);
            if( input_wires > 0) std::cout << "Input only in wires 1.." << input_wires << " of " << stor::Nwires << std::endl;
            std::string mtype = rc_inputs.get<std::string>("mask_type", "binary");
            mask_uniform = (mtype.compare("uniform") == 0) ? 1 : 0;
            std::cout << "Mask type: " << (mask_uniform ? "uniform in [-1,1]" : "binary +1/-1") << std::endl;
            std::string mode = rc_inputs.get<std::string>("input_mode", "field");
            if( mode.compare("current") == 0) {
                input_mode = 1;
                J0 = rc_inputs.get<double>("J0", 0.0);
                dJ = rc_inputs.get<double>("dJ", 0.0);
                stor::j_dens = 1.0;              // J0 and dJ are given directly in A/m^2
                calculate::ac_current = true;
                std::cout << "Input mode: current, J0 = " << J0 << " A/m^2, dJ = " << dJ
                          << " A/m^2, common field amplitude H0 = " << Hc << " A/m" << std::endl;
            } else {
                input_mode = 0;
                std::cout << "Input mode: field, H0 = " << Hc << " A/m, dH = " << dH << " A/m" << std::endl;
            }

            // the multi-wire integrator is set up in initialize() only for Nwires > 1;
            // set it up here as well so that RC_multi also runs as a single-wire baseline
            if( stor::Nwires == 1) integrate::multi_dw::setup( 1);
            std::cout << "Number of wires = " << stor::Nwires << std::endl;
            std::cout << "tau = " << tau << ", theta = " << theta << ", nodes per wire = " << no_nodes << std::endl;

            std::string filename = rc_inputs.get<std::string>("file", "sine_square_init");
            reservoir::get_input_data(filename, input_x, input_y);

            std::vector<double> x_train, y_train, x_valid, y_valid;
            for( int i = 0; i < input_x.size()/2; i++) {
                x_train.push_back(input_x[i]);
                y_train.push_back(input_y[i]);
                x_valid.push_back(input_x[i + input_x.size()/2]);
                y_valid.push_back(input_y[i + input_x.size()/2]);
            }

            double Ncorrect = multi_dw_batch_training( x_train, y_train, x_valid, y_valid);
            std::ofstream res("rc_multi_result.data");
            res << "#Nwires\tNv\ttheta\tinput_mode\tH0\tdH\tJ0\tdJ\tT\tseparation\tcoupling\tmask\tseed\tNcorrect_test\tNtest\taccuracy_test\tcv_mse\tcv_accuracy" << std::endl;
            res << stor::Nwires << "\t" << no_nodes << "\t" << theta << "\t" << (input_mode == 1 ? "current" : "field") << "\t"
                << Hc << "\t" << dH << "\t" << J0 << "\t" << dJ << "\t" << stor::T0 << "\t" << stor::rij << "\t"
                << stor::use_DW_coupling << "\t" << (mask_uniform ? "uniform" : "binary") << "\t" << seed << "\t" << Ncorrect << "\t"
                << y_valid.size() << "\t" << Ncorrect/double(y_valid.size()) << "\t"
                << cv_best_mse << "\t" << cv_best_accuracy << std::endl;
            res.close();
            return 1;
        }

        int run_field_sequence()
        {

            // Input is read and stored in a map class
            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");

            // Print out the input values that have been recognised
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();

            //Hc = rc_inputs.get<double>("H0");
            //dH = rc_inputs.get<double>("dH");
            int seed = rc_inputs.get<int>("seed");
            rng.seed(seed);


            Hc = rc_inputs.get<double>("H0");
            dH = rc_inputs.get<double>("dH");
            no_nodes = rc_inputs.get<int>("Nv");
            tau = rc_inputs.get<double>("T");
            theta = tau/no_nodes;

            std::cout << "tau = " << tau << std::endl;
            std::cout << "theta = " << theta << std::endl;
            std::cout << "Number of nodes = " << no_nodes << std::endl;

            // Access input values through get function with type template
            std::string filename = rc_inputs.get<std::string>("file", "Jin");

            int Nv = rc_inputs.get<int>("Nv");
            int Ns = rc_inputs.get<int>("Ns");

            array_t<2,double> input_x;
            array_t<2,double> Signal;

            input_x.assign(Ns, Nv, 0.0);
            Signal.assign(Ns, Nv, 0.0);

            std::ifstream input (filename.c_str());
            if(input.is_open() ){
                for (int i = 0; i < Ns; i++) {
                    for ( int j = 0; j < Nv; j++) {
                        double x =0;
                        input >> x;
                        input_x(i,j) = x;
                    }
                }
                input.close();
            }



            std::string outfilename = rc_inputs.get<std::string>("outfile", "Jout");
            std::ofstream outstream;
            outstream.open(outfilename.c_str());

            // we calculate the no of steps needed to be performed per node
            no_steps_per_node=std::round(theta / integrate::Dt);
            std::cout << "Steps per node = " << no_steps_per_node << std::endl;

            double time = 0.0;
            for (int t=0; t<Ns; t++)
            {
                //outstream << t << "\t" << input_x[t] << "\t";

                for (int i=0; i<no_nodes;i++)
                {
                    //store the average position of the DW
                    double average_position=0.0;

                    // recalculate the field
                    stor::V0 = Hc + dH*input_x(t,i);

                    // In this loop we average over a time=theta
                    for (int j=0; j<no_steps_per_node; j++){
                        integrate::runge_kutta(time);
                        average_position+= stor::x_dw*stor::x_dw*1e18;
                        //if (j%100 == 99) std::cerr << time*1e9 << "\t" << stor::x_dw*1e9 << "\t" << stor::V0 << "\t" << sqrt(average_position/no_steps_per_node) << std::endl;
                    }

                    // store the position of the domain wall into array of outputs
                    Signal(t,i) = sqrt(average_position/no_steps_per_node);
                    // Signal(t,i) = (stor::x_dw/1e-7);
                    if ( outstream.is_open() )
                        outstream << Signal(t,i) << "\t";
                }
                outstream << std::endl;
            }
            outstream.close();

            return 1;
        }

        int run_transient()
        {

            // Input is read and stored in a map class
            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");

            // Print out the input values that have been recognised
            std::cout << "Stored values: " << std::endl;
            rc_inputs.print();

            //Hc = rc_inputs.get<double>("H0");
            //dH = rc_inputs.get<double>("dH");
            int seed = rc_inputs.get<int>("seed");
            rng.seed(seed);


            Hc = rc_inputs.get<double>("H0");
            dH = rc_inputs.get<double>("dH");


            no_nodes = rc_inputs.get<int>("Nv");
            tau = rc_inputs.get<double>("T");

            theta = tau/no_nodes;

            std::cout << "tau = " << tau << std::endl;
            std::cout << "theta = " << theta << std::endl;
            std::cout << "Number of nodes = " << no_nodes << std::endl;

            // Access input values through get function with type template
            std::string filename = rc_inputs.get<std::string>("file");

            int Nv = no_nodes;
            int Nd = rc_inputs.get<int>("Nd");
            int Ns = rc_inputs.get<int>("Ns");

            array_t<2,double> input_x;
            array_t<2,double> Signal;

            input_x.assign(Ns, Nd, 0.0);
            Signal.assign(Ns, Nd*Nv, 0.0);

            std::ifstream input (filename.c_str());
            if(input.is_open() ){
                for (int i = 0; i < Ns; i++) {
                    for ( int j = 0; j < Nd; j++) {
                        double x =0;
                        input >> x;
                        input_x(i,j) = x;
                    }
                }
                input.close();
            }



            std::string outfilename = rc_inputs.get<std::string>("outfile");
            std::ofstream outstream;
            outstream.open(outfilename.c_str());

            // we calculate the no of steps needed to be performed per node
            no_steps_per_node=std::round(theta / integrate::Dt);
            std::cout << "Steps per node = " << no_steps_per_node << std::endl;

            double time = 0.0;
            for (int t=0; t<Ns; t++)
            {
                //outstream << t << "\t" << input_x[t] << "\t";

                // loop over the input dimensions
                for (int i=0; i<Nd;i++)
                {
                    // recalculate the field
                    stor::V0 = Hc + dH*input_x(t,i);
                    stor::x_dw = 0.0;
                    stor::phi_dw = 0.0;

                    for ( int n=0; n < Nv; n++){

                        // In this loop we average over a time=theta
                        for (int j=0; j<no_steps_per_node; j++){
                            integrate::runge_kutta(time);
                            //if (j%100 == 99) outstream << time*1e9 << "\t" << stor::x_dw*1e7 << "\t" << stor::V0 << std::endl;
                        }

                        // store the position of the domain wall into array of outputs
                        Signal(t,Nv*i + n) = (stor::x_dw/1e-7);
                        if ( outstream.is_open() )
                            outstream << Signal(t,Nv*i + n) << "\t";
                    }

                }
                outstream << std::endl;
            }
            outstream.close();

            return 1;
        }

// In this routine we calculate the dynamics of multiwires by modulating the amplitude of the spin torque current
        int multi_wires_dynamics(){

            input_map_t rc_inputs;
            rc_inputs.read_file("rc_input");

            std::cout << "Stored values:"<<std::endl;
            rc_inputs.print();

            no_nodes= rc_inputs.get<double>("Nv");
            tau=rc_inputs.get<double>("T");

            //number of virtual nodes Nv
            //number of samples Ns
            int Nv=rc_inputs.get<int>("Nv");
            int Ns=rc_inputs.get<int>("Ns");
            // Access input values through get function with type template
            std::string filename = rc_inputs.get<std::string>("file");
            array_t<2,double> input_x;
            array_t<2,double> Signal;

            input_x.assign(Ns, stor::Nwires, 0.0);
            Signal.assign(Ns, stor::Nwires, 0.0);

            std::cout << "Opening file: " << filename << std::endl;
            std::ifstream input (filename.c_str());
            if(input.is_open()){
                for(int i=0; i<Ns; i++){
                    for( int j=0; j<stor::Nwires; j++){
                        double x=0;
                        input >> x;
                        input_x(i,j) = x; //times mask
                        //std::cout<<input_x(i,j)<<"\t"<<x<<std::endl;
                    }

                }
                input.close();
            }

            theta = tau / double(Nv);
            no_steps_per_node=std::round(theta / integrate::Dt);

            std::ofstream outstream;
            outstream.open("Processed_signal_mdw.txt");
            std::ofstream outstream2;
            outstream2.open("Current_signal.txt");


            std::cout<<"Running the multi-DW dynamics"<<std::endl;

            std::cout << "Steps per node = " << no_steps_per_node << std::endl;
            stor::u_dw.resize(Ns,0.0);
            stor::j_dens_dw.resize(Ns, 0.0);
            double time=0.0;


            //call the routine to read the spectogram

            outstream2<<"Time"<<"\t"<<"jdens"<<"\t"<<"u(t)"<<stor::temperature_columns_header<<std::endl;
            outstream2 << std::setprecision(12);
            //loop over samples
            for (int i=0; i<Ns; i++){

                //loop over wires
                for(int k=0; k<stor::Nwires;k++){
                    //reset the position
                    stor::j_dens_dw[k]=input_x(i,k);
                }

                //run integration
                for (int t=0; t<no_steps_per_node/2; t++){
                    integrate::multi_dw::runge_kutta(stor::x_coord, stor::phi_coord, time, integrate::Dt);
                    if (t % 100 == 0) { outstream2<<time<<"\t"<<stor::j_dens_dw[0]<< "\t"<<stor::H_DW[1] << "\t" << stor::x_coord[0] << "\t" << stor::x_coord[1] <<
			   "\t"<<stor::x_coord[2]<<"\t"<<stor::x_coord[3];
                        stor::write_temperature_columns(outstream2, time); outstream2 << std::endl; }
                }

                for(int k=0;k<stor::Nwires;k++)
                    stor::j_dens_dw[k]=0.0;

                for (int t2=no_steps_per_node/2; t2<no_steps_per_node; t2++){
                    integrate::multi_dw::runge_kutta(stor::x_coord, stor::phi_coord, time, integrate::Dt);
                    if (t2 % 100 == 0) { outstream2<<time<<"\t"<<stor::j_dens_dw[0]<< "\t"<<stor::H_DW[1] << "\t" << stor::x_coord[0] << "\t" << stor::x_coord[1] <<
			   "\t"<<stor::x_coord[2]<<"\t"<<stor::x_coord[3];
                        stor::write_temperature_columns(outstream2, time); outstream2 << std::endl; }
                }

                for (int k=0; k<stor::Nwires; k++)
                    Signal(i,k)=stor::x_coord[k];


            }
            for (int i=0; i<Ns; i++){
                for (int j=0; j<stor::Nwires;j++){
                    outstream<<Signal(i,j)<<"\t";
                }
                outstream<<std::endl;
            }


            outstream.close();
            outstream2.close();
            return 0;
        }//end of the routine
    }//end of the namespace



