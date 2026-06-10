#include "../include/funciones_solidos.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <stdlib.h>
#include <omp.h>
#include <tuple>
#include <fstream>


//1D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
vector<double> elem_1d_2n_solido::Ns(const vector<double> rho) const{
    return {{(1.0-rho[0])/2.0, 
             (1.0+rho[0])/2.0}};
}
vector<vector<double> > elem_1d_2n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-0.5, 
                                                        0.5}};
    else return vector<vector<double> > {{-0.5}, 
                                         {0.5}};
}

/*
vector<vector<double> > elem_1d_2n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-0.5, 
                                                        0.5}};
    else return vector<vector<double> > {{-0.5}, 
                                         {0.5}};
}
*/
vector<vector<double> > elem_1d_2n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_1d_2n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_1d_2n_solido::invertir_nodos(){swap(nodos[0], nodos[1]);}
//------------

vector<double> elem_1d_3n_solido::Ns(const vector<double> rho) const{
    return {{(pow(rho[0], 2.0)-rho[0])/2.0, 
              1-pow(rho[0], 2.0), 
             (pow(rho[0], 2.0)+rho[0])/2.0}};
}
vector<vector<double> > elem_1d_3n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{(2*rho[0]-1.0)/2.0, 
                                                       -2.0*rho[0], 
                                                       (2*rho[0]+1.0)/2.0}};
    else return vector<vector<double> > {{(2*rho[0]-1.0)/2.0}, 
                                         {-2.0*rho[0]}, 
                                         {(2*rho[0]+1.0)/2.0}};
}

/*
vector<vector<double> > elem_1d_3n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{(2*rho[0]-1.0)/2.0, 
                                                       -2.0*rho[0], 
                                                       (2*rho[0]+1.0)/2.0}};
    else return vector<vector<double> > {{(2*rho[0]-1.0)/2.0}, 
                                         {-2.0*rho[0]}, 
                                         {(2*rho[0]+1.0)/2.0}};
}
*/
vector<vector<double> > elem_1d_3n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_1d_3n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_1d_3n_solido::invertir_nodos() { swap(nodos[0], nodos[1]); }
//------------

vector<double> elem_1d_4n_solido::Ns(const vector<double> rho) const{
    return {{-0.5625*pow(rho[0], 3.0)+0.5625*pow(rho[0], 2)  +0.0625*rho[0]-0.0625, 
              1.6875*pow(rho[0], 3.0)-0.5625*pow(rho[0], 2.0)-1.6875*rho[0]+0.5625, 
             -1.6875*pow(rho[0], 3.0)-0.5625*pow(rho[0], 2.0)+1.6875*rho[0]+0.5625,
              0.5625*pow(rho[0], 3.0)+0.5625*pow(rho[0], 2)  -0.0625*rho[0]-0.0625}};
}
vector<vector<double> > elem_1d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625, 
                                                        5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875, 
                                                       -5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875,
                                                        1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
    else return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625}, 
                                          {5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875}, 
                                         {-5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875},
                                          {1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
}

/*
vector<vector<double> > elem_1d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625, 
                                                        5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875, 
                                                       -5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875,
                                                        1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
    else return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625}, 
                                          {5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875}, 
                                         {-5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875},
                                          {1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
}
*/
vector<vector<double> > elem_1d_4n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_1d_4n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_1d_4n_solido::invertir_nodos() {
    swap(nodos[0], nodos[3]);
    swap(nodos[1], nodos[2]);
}
//2D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

vector<double> elem_2d_3n_solido::Ns(const vector<double> rho) const{
    return {{1-rho[0]-rho[1], 
             rho[0], 
             rho[1]}};
}
vector<vector<double> > elem_2d_3n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1, 
                                                        1, 
                                                        0}, 
                                                      {-1, 
                                                        0, 
                                                        1}};
    else return vector<vector<double> > {{-1, 
                                          -1}, 
                                          {1, 
                                           0}, 
                                          {0, 
                                           1}};
}

/*
vector<vector<double> > elem_2d_3n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1, 
                                                        0, 
                                                        -1}, 
                                                      {0, 
                                                       -1, 
                                                       -1}, 
                                                      {1, 
                                                       0, 
                                                       0}, 
                                                      {0, 
                                                       0, 
                                                       1}, 
                                                      {0, 
                                                       1, 
                                                       1}, 
                                                      {0, 
                                                       0, 
                                                       0}};
    else return vector<vector<double> > {{-1, 
                                          0, 
                                          1, 
                                          0, 
                                          0, 
                                          0}, 
                                         {0, 
                                          -1, 
                                          0, 
                                          0, 
                                          0, 
                                          1}, 
                                         {-1, 
                                          -1, 
                                          0, 
                                          1, 
                                          1, 
                                          0}};
}
*/
vector<vector<double> > elem_2d_3n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_2d_3n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_2d_3n_solido::invertir_nodos() { swap(nodos[1], nodos[2]);}
//------------

vector<double> elem_2d_4n_solido::Ns(const vector<double> rho) const{
    return {{((1-rho[0])/2.0)*((1-rho[1])/2.0), 
             ((1+rho[0])/2.0)*((1-rho[1])/2.0),
             ((1+rho[0])/2.0)*((1+rho[1])/2.0),
             ((1-rho[0])/2.0)*((1+rho[1])/2.0)}};
}
vector<vector<double> > elem_2d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{(-1.0/2.0)*((1-rho[1])/2.0),
                                                       ( 1.0/2.0)*((1-rho[1])/2.0),
                                                       ( 1.0/2.0)*((1+rho[1])/2.0),
                                                       (-1.0/2.0)*((1+rho[1])/2.0)},
                                                      {(-1.0/2.0)*((1-rho[0])/2.0),
                                                       (-1.0/2.0)*((1+rho[0])/2.0),
                                                       ( 1.0/2.0)*((1+rho[0])/2.0),
                                                       ( 1.0/2.0)*((1-rho[0])/2.0)}};
    else return vector<vector<double> > {{(-1.0/2.0)*((1-rho[1])/2.0),
                                          (-1.0/2.0)*((1-rho[0])/2.0)},
                                         {( 1.0/2.0)*((1-rho[1])/2.0),
                                          (-1.0/2.0)*((1+rho[0])/2.0)},
                                         {( 1.0/2.0)*((1+rho[1])/2.0),
                                          ( 1.0/2.0)*((1+rho[0])/2.0)},
                                         {(-1.0/2.0)*((1+rho[1])/2.0),
                                          ( 1.0/2.0)*((1-rho[0])/2.0)}};
}

/*
vector<vector<double> > elem_2d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{(-1.0/2.0)*((1-rho[1])/2.0),
                                                       0,
                                                       (-1.0/2.0)*((1-rho[0])/2.0)},
                                                      {0,
                                                       (-1.0/2.0)*((1-rho[0])/2.0),
                                                       (-1.0/2.0)*((1-rho[1])/2.0)},
                                                      {( 1.0/2.0)*((1-rho[1])/2.0),
                                                       0,
                                                       (-1.0/2.0)*((1+rho[0])/2.0)},
                                                      {0,
                                                       (-1.0/2.0)*((1+rho[0])/2.0),
                                                       ( 1.0/2.0)*((1-rho[1])/2.0)},
                                                      {( 1.0/2.0)*((1+rho[1])/2.0),
                                                       0,
                                                       ( 1.0/2.0)*((1+rho[0])/2.0)},
                                                      {0,
                                                       ( 1.0/2.0)*((1+rho[0])/2.0),
                                                       ( 1.0/2.0)*((1+rho[1])/2.0)},
                                                      {(-1.0/2.0)*((1+rho[1])/2.0),
                                                       0,
                                                       ( 1.0/2.0)*((1-rho[0])/2.0)},
                                                      {0,
                                                       ( 1.0/2.0)*((1-rho[0])/2.0),
                                                       (-1.0/2.0)*((1+rho[1])/2.0)}};
    else return vector<vector<double> > {{(-1.0/2.0)*((1-rho[1])/2.0),
                                          0,
                                          ( 1.0/2.0)*((1-rho[1])/2.0),
                                          0,
                                          ( 1.0/2.0)*((1+rho[1])/2.0),
                                          0,
                                          (-1.0/2.0)*((1+rho[1])/2.0),
                                          0},
                                         {0,
                                          (-1.0/2.0)*((1-rho[0])/2.0),
                                          0,
                                          (-1.0/2.0)*((1+rho[0])/2.0),
                                          0,
                                          ( 1.0/2.0)*((1+rho[0])/2.0),
                                          0,
                                          ( 1.0/2.0)*((1-rho[0])/2.0)},
                                         {(-1.0/2.0)*((1-rho[0])/2.0),
                                          (-1.0/2.0)*((1-rho[1])/2.0),
                                          (-1.0/2.0)*((1+rho[0])/2.0),
                                          ( 1.0/2.0)*((1-rho[1])/2.0),
                                          ( 1.0/2.0)*((1+rho[0])/2.0),
                                          ( 1.0/2.0)*((1+rho[1])/2.0),
                                          ( 1.0/2.0)*((1-rho[0])/2.0),
                                          (-1.0/2.0)*((1+rho[1])/2.0)}};
}
*/
vector<vector<double> > elem_2d_4n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_2d_4n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_2d_4n_solido::invertir_nodos() { swap(nodos[1], nodos[3]); }
//------------

vector<double> elem_2d_6n_solido::Ns(const vector<double> rho) const{
    return {{(1.0-2.0*rho[0]-2*rho[1])*(1.0-rho[0]-rho[1]), //VERIFICADA
             4.0*(1.0-rho[0]-rho[1])*rho[0],                //VERIFICADA
             (2.0*rho[0]-1)*rho[0],                         //VERIFICADA
             4.0*rho[0]*rho[1],                             //VERIFICADA
             (2.0*rho[1]-1)*rho[1],                         //VERIFICADA
             4.0*(1.0-rho[0]-rho[1])*rho[1]}};              //VERIFICADA
}
vector<vector<double> > elem_2d_6n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1],  //VERIFICADA
                                                       4.0-8.0*rho[0]-4.0*rho[1],   //VERIFICADA
                                                        4.0*rho[0]-1,               //VERIFICADA
                                                        4.0*rho[1],                 //VERIFICADA
                                                        0.0,                        //VERIFICADA
                                                        -4.0*rho[1]},               //VERIFICADA
                                                      {-3.0+4.0*rho[0]+4.0*rho[1],  //VERIFICADA
                                                        -4.0*rho[0],                //VERIFICADA
                                                        0.0,                        //VERIFICADA
                                                        4.0*rho[0],                 //VERIFICADA
                                                        4.0*rho[1]-1,               //VERIFICADA
                                                        4.0-4.0*rho[0]-8.0*rho[1]}};//VERIFICADA
    else return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1],               //VERIFICADA
                                          -3.0+4.0*rho[0]+4.0*rho[1]},              //VERIFICADA
                                         {4.0-8.0*rho[0]-4.0*rho[1],                //VERIFICADA
                                          -4.0*rho[0]},                             //VERIFICADA
                                         {4.0*rho[0]-1,                             //VERIFICADA
                                          0.0},                                     //VERIFICADA
                                         {4.0*rho[1],                               //VERIFICADA
                                          4.0*rho[0]},                              //VERIFICADA
                                         {0.0,                                      //VERIFICADA
                                          4.0*rho[1]-1},                            //VERIFICADA
                                         {-4.0*rho[1],                              //VERIFICADA
                                          4.0-4.0*rho[0]-8.0*rho[1]}};              //VERIFICADA
}

/*
vector<vector<double> > elem_2d_6n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1],
                                                       0.0,
                                                       -3.0+4.0*rho[0]+4.0*rho[1]},
                                                      {0.0,
                                                       -3.0+4.0*rho[0]+4.0*rho[1],
                                                       -3.0+4.0*rho[0]+4.0*rho[1]},
                                                      {4.0-8.0*rho[0]-4.0*rho[1],
                                                       0.0,
                                                       -4.0*rho[0]},
                                                      {0.0,
                                                       -4.0*rho[0],
                                                       4.0-8.0*rho[0]-4.0*rho[1]},
                                                      {4.0*rho[0]-1,
                                                       0.0,
                                                       0.0},
                                                      {0.0,
                                                       0.0,
                                                       4.0*rho[0]-1},
                                                      {4.0*rho[1],
                                                       0.0,
                                                       4.0*rho[0]},
                                                      {0.0,
                                                       4.0*rho[0],
                                                       4.0*rho[1]},
                                                      {0.0,
                                                       0.0,
                                                       4.0*rho[1]-1},
                                                      {0.0,
                                                       4.0*rho[1]-1,
                                                       0.0},
                                                      {-4.0*rho[1],
                                                       0.0,
                                                       4.0-4.0*rho[0]-8.0*rho[1]},
                                                      {0.0,
                                                       4.0-4.0*rho[0]-8.0*rho[1],
                                                       -4.0*rho[1]}};
    else return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1],
                                          0.0,
                                          4.0-8.0*rho[0]-4.0*rho[1],
                                          0.0,
                                          4.0*rho[0]-1,
                                          0.0,
                                          4.0*rho[1],
                                          0.0,
                                          0.0,
                                          0.0,
                                          -4.0*rho[1],
                                          0.0},
                                         {0.0,
                                          -3.0+4.0*rho[0]+4.0*rho[1],
                                          0.0,
                                          -4.0*rho[0],
                                          0.0,
                                          0.0,
                                          0.0,
                                          4.0*rho[0],
                                          0.0,
                                          4.0*rho[1]-1,
                                          0.0,
                                          4.0-4.0*rho[0]-8.0*rho[1]},
                                         {-3.0+4.0*rho[0]+4.0*rho[1],
                                          -3.0+4.0*rho[0]+4.0*rho[1],
                                          -4.0*rho[0],
                                          4.0-8.0*rho[0]-4.0*rho[1],
                                          0.0,
                                          4.0*rho[0]-1,
                                          4.0*rho[0],
                                          4.0*rho[1],
                                          4.0*rho[1]-1,
                                          0.0,
                                          4.0-4.0*rho[0]-8.0*rho[1],
                                          -4.0*rho[1]}};
}
*/
vector<vector<double> > elem_2d_6n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_2d_6n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_2d_6n_solido::invertir_nodos() {
    swap(nodos[1], nodos[2]);
    swap(nodos[3], nodos[5]);
}
//------------
vector<double> elem_2d_8n_solido::Ns(const vector<double> rho) const{
    return {{(1.0/4.0)*(1-rho[0])*(rho[1]-1)*(rho[0]+rho[1]+1), //VERIFICADA
             (1.0/2.0)*(1-pow(rho[0], 2))*(1-rho[1]),           //VERIFICADA
             (1.0/4.0)*(1+rho[0])*(rho[1]-1)*(-rho[0]+rho[1]+1),//VERIFICADA
             (1.0/2.0)*(1+rho[0])*(1-pow(rho[1], 2)),           //VERIFICADA
             (1.0/4.0)*(1+rho[0])*(1+rho[1])*( rho[0]+rho[1]-1),//VERIFICADA
             (1.0/2.0)*(1-pow(rho[0], 2))*(1+rho[1]),           //VERIFICADA
             (1.0/4.0)*(rho[0]-1)*(1+rho[1])*(rho[0]-rho[1]+1), //VERIFICADA
             (1.0/2.0)*(1-rho[0])*(1-pow(rho[1], 2))}};         //VERIFICADA
}
vector<vector<double> > elem_2d_8n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1]), //1, p VERIFICADA
                                                       (rho[1]-1)*rho[0],                       //2, p VERIFICADA
                                                       -(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1]), //3, p VERIFICADA
                                                       (1.0/2.0)*(1-pow(rho[1], 2)),            //4, p VERIFICADA
                                                       (1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1]),  //5, p VERIFICADA
                                                       -1.0*(rho[1]+1)*rho[0],                  //6, p VERIFICADA
                                                       (1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1]),  //7, p VERIFICADA
                                                       (1.0/2.0)*(pow(rho[1], 2)-1)},           //8, p VERIFICADA
                                                      {-(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0]), //1, n VERIFICADA
                                                       (1.0/2.0)*(pow(rho[0], 2)-1),            //2, n VERIFICADA
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0]),  //3, n VERIFICADA
                                                       -1.0*(rho[0]+1)*rho[1],                  //4, n VERIFICADA
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0]),  //5, n VERIFICADA
                                                       (1.0/2.0)*(1-pow(rho[0], 2)),            //6, n VERIFICADA
                                                       -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0]), //7, n VERIFICADA
                                                       (rho[0]-1)*rho[1]}};                     //8, n VERIFICADA

    else return vector<vector<double> > {{-(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1]),              //1, p VERIFICADA
                                          -(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0])},             //1, n VERIFICADA
                                        {(rho[1]-1)*rho[0],                                     //2, p VERIFICADA
                                         (1.0/2.0)*(pow(rho[0], 2)-1)},                         //2, n VERIFICADA
                                        {-(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1]),               //3, p VERIFICADA
                                         (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0])},               //3, n VERIFICADA
                                        {(1.0/2.0)*(1-pow(rho[1], 2)),                          //4, p VERIFICADA
                                         -1.0*(rho[0]+1)*rho[1]},                               //4, n VERIFICADA
                                        {(1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1]),                //5, p VERIFICADA
                                         (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0])},               //5, n VERIFICADA
                                        {-1.0*(rho[1]+1)*rho[0],                                //6, p VERIFICADA
                                         (1.0/2.0)*(1-pow(rho[0], 2))},                         //6, n VERIFICADA
                                        {(1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1]),                //7, p VERIFICADA
                                         -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0])},              //7, n VERIFICADA
                                        {(1.0/2.0)*(pow(rho[1], 2)-1),                          //8, p VERIFICADA
                                         (rho[0]-1)*rho[1]}};                                   //8, n VERIFICADA
}

/*
vector<vector<double> > elem_2d_8n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1]),
                                                       0.0,
                                                       -(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0])},
                                                      {0.0,
                                                       -(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0]),
                                                       -(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1])},
                                                      {(rho[1]-1)*rho[0],
                                                       0.0,
                                                       (1.0/2.0)*(pow(rho[0], 2)-1)},
                                                      {0.0,
                                                       (1.0/2.0)*(pow(rho[0], 2)-1),
                                                       (rho[1]-1)*rho[0]},
                                                      {-(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1]),
                                                       0.0,
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0])},
                                                      {0.0,
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0]),
                                                       -(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1])},
                                                      {(1.0/2.0)*(1-pow(rho[1], 2)),
                                                       0.0,
                                                       -1.0*(rho[0]+1)*rho[1]},
                                                      {0.0,
                                                       -1.0*(rho[0]+1)*rho[1],
                                                       (1.0/2.0)*(1-pow(rho[1], 2))},
                                                      {(1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1]),
                                                       0.0,
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0])},
                                                      {0.0,
                                                       (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0]),
                                                       (1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1])},
                                                      {-1.0*(rho[1]+1)*rho[0],
                                                       0.0,
                                                       (1.0/2.0)*(1-pow(rho[0], 2))},
                                                      {0.0,
                                                       (1.0/2.0)*(1-pow(rho[0], 2)),
                                                       -1.0*(rho[1]+1)*rho[0]},
                                                      {(1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1]),
                                                       0.0,
                                                       -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0])},
                                                      {0.0,
                                                       -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0]),
                                                       (1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1])},
                                                      {(1.0/2.0)*(pow(rho[1], 2)-1),
                                                       0.0,
                                                       (rho[0]-1)*rho[1]},
                                                      {0.0,
                                                       (rho[0]-1)*rho[1],
                                                       (1.0/2.0)*(pow(rho[1], 2)-1)}};

    else return vector<vector<double> > {{-(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1]),
                                          0.0,
                                          (rho[1]-1)*rho[0],
                                          0.0,
                                          -(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1]),
                                          0.0,
                                          (1.0/2.0)*(1-pow(rho[1], 2)),
                                          0.0,
                                          (1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1]),
                                          0.0,
                                          -1.0*(rho[1]+1)*rho[0],
                                          0.0,
                                          (1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1]),
                                          0.0,
                                          (1.0/2.0)*(pow(rho[1], 2)-1),
                                          0.0},
                                         {0.0,
                                          -(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0]),
                                          0.0,
                                          (1.0/2.0)*(pow(rho[0], 2)-1),
                                          0.0,
                                          (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0]),
                                          0.0,
                                          -1.0*(rho[0]+1)*rho[1],
                                          0.0,
                                          (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0]),
                                          0.0,
                                          (1.0/2.0)*(1-pow(rho[0], 2)),
                                          0.0,
                                          -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0]),
                                          0.0,
                                          (rho[0]-1)*rho[1]},
                                         {-(1.0/4.0)*(rho[0]-1)*(2*rho[1]+rho[0]),
                                          -(1.0/4.0)*(rho[1]-1)*(2*rho[0]+rho[1]),
                                          (1.0/2.0)*(pow(rho[0], 2)-1),
                                          (rho[1]-1)*rho[0],
                                          (1.0/4.0)*(rho[0]+1)*(2*rho[1]-rho[0]),
                                          -(1.0/4.0)*(rho[1]-1)*(2*rho[0]-rho[1]),
                                          -1.0*(rho[0]+1)*rho[1],
                                          (1.0/2.0)*(1-pow(rho[1], 2)),
                                          (1.0/4.0)*(rho[0]+1)*(2*rho[1]+rho[0]),
                                          (1.0/4.0)*(rho[1]+1)*(2*rho[0]+rho[1]),
                                          (1.0/2.0)*(1-pow(rho[0], 2)),
                                          -1.0*(rho[1]+1)*rho[0],
                                          -(1.0/4.0)*(rho[0]-1)*(2*rho[1]-rho[0]),
                                          (1.0/4.0)*(rho[1]+1)*(2*rho[0]-rho[1]),
                                          (rho[0]-1)*rho[1],
                                          (1.0/2.0)*(pow(rho[1], 2)-1)}};
}
*/
vector<vector<double> > elem_2d_8n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_2d_8n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_2d_8n_solido::invertir_nodos() {
    // Inversión de los 4 vértices principales
    swap(nodos[1], nodos[3]);
    
    // Inversión de los 4 nodos intermedios de las aristas
    swap(nodos[4], nodos[7]);
    swap(nodos[5], nodos[6]);
}
//3D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

vector<double> elem_3d_4n_solido::Ns(const vector<double> rho) const{
    return {{1-rho[0]-rho[1]-rho[2], rho[0], rho[1], rho[2]}};
}
vector<vector<double> > elem_3d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1, 1, 0, 0}, {-1, 0, 1, 0}, {-1, 0, 0, 1}};
    else return vector<vector<double> > {{-1, -1, -1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
}

/*
vector<vector<double> > elem_3d_4n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1, 0, 0, -1, -1, -1},
                                                      {0, -1, 0, -1, -1, -1},
                                                      {0, 0, -1, -1, -1, -1},
                                                      {1, 0, 0, 0, 1, 0},
                                                      {0, 0, 0, 1, 0, 0},
                                                      {0, 0, 0, 0, 0, 1},
                                                      {0, 0, 0, 0, 1, 0},
                                                      {0, 1, 0, 1, 0, 0},
                                                      {0, 0, 0, 0, 0, 1},
                                                      {0, 0, 0, 0, 0, 0},
                                                      {0, 0, 1, 0, 0, 0},
                                                      {0, 0, 0, 0, 1, 0}};
    else return vector<vector<double> > {{-1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0},
                                         {0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0},
                                         {0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1},
                                         {-1, -1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0},
                                         {0, -1, -1, 0, 0, 0, 0, 0, 1, 0, 1, 0},
                                         {-1, 0, -1, 0, 0, 1, 0, 0, 0, 1, 0, 0}};
}
*/
vector<vector<double> > elem_3d_4n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_3d_4n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_3d_4n_solido::invertir_nodos() { swap(nodos[1], nodos[2]); }
//------------

vector<double> elem_3d_10n_solido::Ns(const vector<double> rho) const{
    return {{(1.0-rho[0]-rho[1]-rho[2])*(1.0-2.0*rho[0]-2.0*rho[1]-2.0*rho[2]),//VERIFICADA
             rho[0]*(2.0*rho[0]-1),                                            //VERIFICADA
             rho[1]*(2.0*rho[1]-1),                                            //VERIFICADA
             rho[2]*(2.0*rho[2]-1),                                            //VERIFICADA
             4.0*(1.0-rho[0]-rho[1]-rho[2])*rho[0],                            //VERIFICADA
             4.0*rho[0]*rho[1],                                                //VERIFICADA
             4.0*(1.0-rho[0]-rho[1]-rho[2])*rho[1],                            //VERIFICADA
             4.0*(1.0-rho[0]-rho[1]-rho[2])*rho[2],                            //VERIFICADA
             4.0*rho[0]*rho[2],                                                //VERIFICADA
             4.0*rho[1]*rho[2]}};                                              //VERIFICADA
}
vector<vector<double> > elem_3d_10n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                                       4.0*rho[0]-1,
                                                       0.0, 
                                                       0.0, 
                                                       4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2],
                                                       4.0*rho[1], 
                                                       -4.0*rho[1], 
                                                       -4.0*rho[2], 
                                                       4.0*rho[2], 
                                                       0.0},
                                                      {-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                                       0.0, 
                                                       4.0*rho[1]-1, 
                                                       0.0, 
                                                       -4.0*rho[0], 
                                                       4.0*rho[0], 
                                                       4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2],
                                                       -4.0*rho[2],
                                                       0.0,
                                                       4.0*rho[2]},
                                                      {-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                                       0.0, 
                                                       0.0, 
                                                       4.0*rho[2]-1, 
                                                       -4.0*rho[0], 
                                                       0.0,
                                                       -4.0*rho[1], 
                                                       4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2],
                                                       4.0*rho[0],
                                                       4.0*rho[1]}};
    else return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2]},
                                         {4.0*rho[0]-1, 0.0, 0.0}, 
                                         {0.0, 4.0*rho[1]-1, 0.0}, 
                                         {0.0, 0.0, 4.0*rho[2]-1}, 
                                         {4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2], -4.0*rho[0], -4.0*rho[0]}, 
                                         {4.0*rho[1], 4.0*rho[0], 0.0}, 
                                         {-4.0*rho[1], 4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2], -4.0*rho[1]}, 
                                         {-4.0*rho[2], -4.0*rho[2], 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2]}, 
                                         {4.0*rho[2], 0.0, 4.0*rho[0]}, 
                                         {0.0, 4.0*rho[2], 4.0*rho[1]}
                                        };
}

/*
vector<vector<double> > elem_3d_10n_solido::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2]},
                                                      {0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0},
                                                      {0.0, 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2]},
                                                      {4.0*rho[0]-1, 0.0, 0.0, 0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0, 4.0*rho[0]-1, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0, 0.0, 0.0, 4.0*rho[0]-1},
                                                      {0.0, 0.0, 0.0, 4.0*rho[1]-1, 0.0, 0.0},
                                                      {0.0, 4.0*rho[1]-1, 0.0, 0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0, 0.0, 4.0*rho[1]-1, 0.0},
                                                      {0.0, 0.0, 0.0, 0.0, 0.0, 4.0*rho[2]-1},
                                                      {0.0, 0.0, 4.0*rho[2]-1, 0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0, 0.0, 4.0*rho[2]-1, 0.0},
                                                      {4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2], 0.0, 0.0, -4.0*rho[0], 0.0, -4.0*rho[0]},
                                                      {0.0, -4.0*rho[0], 0.0, 4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2], -4.0*rho[0], 0.0},
                                                      {0.0, 0.0, -4.0*rho[0], 0.0, -4.0*rho[0], 4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2]},
                                                      {4.0*rho[1], 0.0, 0.0, 4.0*rho[0], 0.0, 0.0},
                                                      {0.0, 4.0*rho[0], 0.0, 4.0*rho[1], 0.0, 0.0},
                                                      {0.0, 0.0, 0.0, 0.0, 4.0*rho[1], 4.0*rho[0]},
                                                      {-4.0*rho[1], 0.0, 0.0, 4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2], 0.0, -4.0*rho[1]},
                                                      {0.0, 4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2], 0.0, -4.0*rho[1], -4.0*rho[1], 0.0},
                                                      {0.0, 0.0, -4.0*rho[1], 0.0, -4.0*rho[1], -4.0*rho[1]},
                                                      {-4.0*rho[2], 0.0, 0.0, -4.0*rho[2], 0.0, 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2]},
                                                      {0.0, -4.0*rho[2], 0.0, -4.0*rho[2], 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2], 0.0},
                                                      {0.0, 0.0, 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2], 0.0, -4.0*rho[2], -4.0*rho[2]},
                                                      {4.0*rho[2], 0.0, 0.0, 0.0, 0.0, 4.0*rho[0]},
                                                      {0.0, 0.0, 0.0, 4.0*rho[2], 4.0*rho[0], 0.0},
                                                      {0.0, 0.0, 4.0*rho[0], 0.0, 4.0*rho[2], 0.0},
                                                      {0.0, 0.0, 0.0, 4.0*rho[2], 0.0, 0.0},
                                                      {0.0, 4.0*rho[2], 0.0, 0.0, 4.0*rho[1], 0.0},
                                                      {0.0, 0.0, 4.0*rho[1], 0.0, 4.0*rho[2], 0.0}};
    else return vector<vector<double> > {{-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, 0.0,
                                          4.0*rho[0]-1, 0.0, 0.0,
                                          0.0, 0.0, 0.0,
                                          0.0, 0.0, 0.0,
                                          4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2], 0.0, 0.0,
                                          4.0*rho[1], 0.0, 0.0,
                                          -4.0*rho[1], 0.0, 0.0,
                                          -4.0*rho[2], 0.0, 0.0,
                                          4.0*rho[2], 0.0, 0.0,
                                          0.0, 0.0, 0.0},
                                         {0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0,
                                          0.0, 0.0, 0.0,
                                          0.0, 4.0*rho[1]-1, 0.0,
                                          0.0, 0.0, 0.0,
                                          0.0, -4.0*rho[0], 0.0,
                                          0.0, 4.0*rho[0], 0.0,
                                          0.0, 4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2], 0.0,
                                          0.0, -4.0*rho[2], 0.0,
                                          0.0, 0.0, 0.0,
                                          0.0, 4.0*rho[2], 0.0},
                                         {0.0, 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                          0.0, 0.0, 0.0,
                                          0.0, 0.0, 0.0,
                                          0.0, 0.0, 4.0*rho[2]-1,
                                          0.0, 0.0, -4.0*rho[0],
                                          0.0, 0.0, 0.0,
                                          0.0, 0.0, -4.0*rho[1],
                                          0.0, 0.0, 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2],
                                          0.0, 0.0, 4.0*rho[0],
                                          0.0, 0.0, 4.0*rho[1]},
                                         {-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0,
                                          0.0, 4.0*rho[0]-1, 0.0,
                                          4.0*rho[1]-1, 0.0, 0.0,
                                          0.0, 0.0, 0.0,
                                          -4.0*rho[0], 4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2], 0.0,
                                          4.0*rho[0], 4.0*rho[1], 0.0,
                                          4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2], -4.0*rho[1], 0.0,
                                          -4.0*rho[2], -4.0*rho[2], 0.0,
                                          0.0, 4.0*rho[2], 0.0,
                                          4.0*rho[2], 0.0, 0.0},
                                         {0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                          0.0, 0.0, 0.0,
                                          0.0, 0.0, 4.0*rho[1]-1,
                                          0.0, 4.0*rho[2]-1, 0.0,
                                          0.0, -4.0*rho[0], -4.0*rho[0],
                                          0.0, 0.0, 4.0*rho[0],
                                          0.0, -4.0*rho[1], 4.0-4.0*rho[0]-8.0*rho[1]-4.0*rho[2],
                                          0.0, 4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2], -4.0*rho[2],
                                          0.0, 4.0*rho[0], 0.0,
                                          0.0, 4.0*rho[1], 4.0*rho[2]},
                                         {-3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2], 0.0, -3.0+4.0*rho[0]+4.0*rho[1]+4.0*rho[2],
                                          0.0, 0.0, 4.0*rho[0]-1,
                                          0.0, 0.0, 0.0,
                                          4.0*rho[2]-1, 0.0, 0.0,
                                          -4.0*rho[0], 0.0, 4.0-8.0*rho[0]-4.0*rho[1]-4.0*rho[2],
                                          0.0, 0.0, 4.0*rho[1],
                                          -4.0*rho[1], 0.0, -4.0*rho[1],
                                          4.0-4.0*rho[0]-4.0*rho[1]-8.0*rho[2], 0.0, -4.0*rho[2],
                                          4.0*rho[0], 0.0, 4.0*rho[2],
                                          4.0*rho[1], 0.0, 0.0}};
}
*/
vector<vector<double> > elem_3d_10n_solido::crear_matriz_B(const vector<vector<double> >& dN_espacial) const {
    int total_dof = n_nodos * n_grados_de_libertad;
    int n_filas_B = (n_dims == 2) ? 3 : 6;

    vector<vector<double> > B(n_filas_B, vector<double>(total_dof, 0.0));

    for (int i = 0; i < n_nodos; i++) {
        int col = i * n_grados_de_libertad;

        if (n_dims == 2) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col]     = dN_espacial[1][i];
            B[2][col + 1] = dN_espacial[0][i];
        }
        else if (n_dims == 3) {
            B[0][col]     = dN_espacial[0][i];
            B[1][col + 1] = dN_espacial[1][i];
            B[2][col + 2] = dN_espacial[2][i];
            B[3][col + 1] = dN_espacial[2][i]; B[3][col + 2] = dN_espacial[1][i];
            B[4][col]     = dN_espacial[2][i]; B[4][col + 2] = dN_espacial[0][i];
            B[5][col]     = dN_espacial[1][i]; B[5][col + 1] = dN_espacial[0][i];
        }
    }
    return B;
}

vector<double> elem_3d_10n_solido::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    int total_dof=n_nodos*n_grados_de_libertad;
    vector<double> f_evaluada(total_dof, 0.0);
    
    double carga_escalar=material.cond_neuman*factor_integracion;
    
    for (int i=0;i<n_nodos;i++){
        int col=i*n_grados_de_libertad;
        //la iteración sobre n_grados_de_libertad hace que la lógica sea 
        //totalmente independiente de si el elemento es 1D, 2D o 3D.
        for(int j=0;j<n_grados_de_libertad;j++){
            f_evaluada[col+j]=N[i]*carga_escalar;
        }
    }
    return f_evaluada;
}

void elem_3d_10n_solido::invertir_nodos() {
    swap(nodos[1], nodos[2]);
    
    swap(nodos[4], nodos[6]);
    swap(nodos[8], nodos[9]);
}



/*
LEGACY
vector<vector<double> > mat_calor(int n, double l, double k){
    double deltax=l/n;
    vector<vector<double> > vect(n, vector<double>(n, 0.0));

    for(int i=0;i<n;i++){
        if(i>0) vect[i-1][i]=vect[i][i-1]=-1.0*(k/deltax);
        vect[i][i]=2.0*(k/deltax);
    }
    vect[n-1][n-1]=1*(k/deltax);

    return vect;
}

vector<double> generar_vector_eccalor(int n, double l, double k, double q, double phi0){
    vector<double> vect(n);
    double deltax=l/n, element=q*deltax;

    for(int i=1;i<vect.size();i++) vect[i]=element;

    vect[0]=(element)+(phi0*k)/deltax;
    vect[vect.size()-1]=element/2.0;
    
    return vect;
}
*/