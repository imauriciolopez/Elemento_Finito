#include "../include/funciones_calor.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <stdlib.h>
#include <omp.h>
#include <tuple>
#include <fstream>

void hello_world_funciones(){
    cout<<"Hello, world! (funciones)"<<endl;
}

//1D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
vector<double> elem_1d_2n::Ns(const vector<double> rho) const{
    return {{(1.0-rho[0])/2.0, 
             (1.0+rho[0])/2.0}};
}

vector<vector<double> > elem_1d_2n::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-0.5, 
                                                        0.5}};
    else return vector<vector<double> > {{-0.5}, 
                                         {0.5}};
}

vector<vector<double> > elem_1d_2n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_1d_2n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_1d_2n::invertir_nodos(){}
//------------

vector<double> elem_1d_3n::Ns(const vector<double> rho) const{
    return {{(pow(rho[0], 2.0)-rho[0])/2.0, 
              1-pow(rho[0], 2.0), 
             (pow(rho[0], 2.0)+rho[0])/2.0}};
}

vector<vector<double> > elem_1d_3n::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{(2*rho[0]-1.0)/2.0, 
                                                       -2.0*rho[0], 
                                                       (2*rho[0]+1.0)/2.0}};
    else return vector<vector<double> > {{(2*rho[0]-1.0)/2.0}, 
                                         {-2.0*rho[0]}, 
                                         {(2*rho[0]+1.0)/2.0}};
}

vector<vector<double> > elem_1d_3n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_1d_3n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_1d_3n::invertir_nodos(){}
//------------

vector<double> elem_1d_4n::Ns(const vector<double> rho) const{
    return {{-0.5625*pow(rho[0], 3.0)+0.5625*pow(rho[0], 2)  +0.0625*rho[0]-0.0625, 
              1.6875*pow(rho[0], 3.0)-0.5625*pow(rho[0], 2.0)-1.6875*rho[0]+0.5625, 
             -1.6875*pow(rho[0], 3.0)-0.5625*pow(rho[0], 2.0)+1.6875*rho[0]+0.5625,
              0.5625*pow(rho[0], 3.0)+0.5625*pow(rho[0], 2)  -0.0625*rho[0]-0.0625}};
}

vector<vector<double> > elem_1d_4n::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625, 
                                                        5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875, 
                                                       -5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875,
                                                        1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
    else return vector<vector<double> > {{-1.6875*pow(rho[0], 2)+1.6875*rho[0]+0.0625}, 
                                          {5.0625*pow(rho[0], 2)-1.6875*rho[0]-1.6875}, 
                                         {-5.0625*pow(rho[0], 2)-1.6875*rho[0]+1.6875},
                                          {1.6875*pow(rho[0], 2)+1.6875*rho[0]-0.0625}};
}

vector<vector<double> > elem_1d_4n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_1d_4n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_1d_4n::invertir_nodos(){}
//2D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

vector<double> elem_2d_3n::Ns(const vector<double> rho) const{
    return {{1-rho[0]-rho[1], 
             rho[0], 
             rho[1]}};
}

vector<vector<double> > elem_2d_3n::DNs(const vector<double> rho, bool transposicion) const{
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

vector<vector<double> > elem_2d_3n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_2d_3n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_2d_3n::invertir_nodos(){}
//------------

vector<double> elem_2d_4n::Ns(const vector<double> rho) const{
    return {{((1-rho[0])/2.0)*((1-rho[1])/2.0), 
             ((1+rho[0])/2.0)*((1-rho[1])/2.0),
             ((1+rho[0])/2.0)*((1+rho[1])/2.0),
             ((1-rho[0])/2.0)*((1+rho[1])/2.0)}};
}

vector<vector<double> > elem_2d_4n::DNs(const vector<double> rho, bool transposicion) const{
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

vector<vector<double> > elem_2d_4n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_2d_4n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_2d_4n::invertir_nodos(){}
//------------

vector<double> elem_2d_6n::Ns(const vector<double> rho) const{
    return {{(1.0-2.0*rho[0]-2*rho[1])*(1.0-rho[0]-rho[1]), //VERIFICADA
             4.0*(1.0-rho[0]-rho[1])*rho[0],                //VERIFICADA
             (2.0*rho[0]-1)*rho[0],                         //VERIFICADA
             4.0*rho[0]*rho[1],                             //VERIFICADA
             (2.0*rho[1]-1)*rho[1],                         //VERIFICADA
             4.0*(1.0-rho[0]-rho[1])*rho[1]}};              //VERIFICADA
}

vector<vector<double> > elem_2d_6n::DNs(const vector<double> rho, bool transposicion) const{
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

vector<vector<double> > elem_2d_6n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_2d_6n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_2d_6n::invertir_nodos(){}
//------------

vector<double> elem_2d_8n::Ns(const vector<double> rho) const{
    return {{(1.0/4.0)*(1-rho[0])*(rho[1]-1)*(rho[0]+rho[1]+1), //VERIFICADA
             (1.0/2.0)*(1-pow(rho[0], 2))*(1-rho[1]),           //VERIFICADA
             (1.0/4.0)*(1+rho[0])*(rho[1]-1)*(-rho[0]+rho[1]+1),//VERIFICADA
             (1.0/2.0)*(1+rho[0])*(1-pow(rho[1], 2)),           //VERIFICADA
             (1.0/4.0)*(1+rho[0])*(1+rho[1])*( rho[0]+rho[1]-1),//VERIFICADA
             (1.0/2.0)*(1-pow(rho[0], 2))*(1+rho[1]),           //VERIFICADA
             (1.0/4.0)*(rho[0]-1)*(1+rho[1])*(rho[0]-rho[1]+1), //VERIFICADA
             (1.0/2.0)*(1-rho[0])*(1-pow(rho[1], 2))}};         //VERIFICADA
}

vector<vector<double> > elem_2d_8n::DNs(const vector<double> rho, bool transposicion) const{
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

vector<vector<double> > elem_2d_8n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_2d_8n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_2d_8n::invertir_nodos(){}
//3D---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

vector<double> elem_3d_4n::Ns(const vector<double> rho) const{
    return {{1-rho[0]-rho[1]-rho[2], rho[0], rho[1], rho[2]}};
}

vector<vector<double> > elem_3d_4n::DNs(const vector<double> rho, bool transposicion) const{
    if(transposicion) return vector<vector<double> > {{-1, 1, 0, 0}, {-1, 0, 1, 0}, {-1, 0, 0, 1}};
    else return vector<vector<double> > {{-1, -1, -1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
}

vector<vector<double> > elem_3d_4n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_3d_4n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_3d_4n::invertir_nodos(){}
//------------

vector<double> elem_3d_10n::Ns(const vector<double> rho) const{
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

vector<vector<double> > elem_3d_10n::DNs(const vector<double> rho, bool transposicion) const{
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

vector<vector<double> > elem_3d_10n::crear_matriz_B(const vector<vector<double> >& dN_espacial) const{
    return dN_espacial;
}

vector<double> elem_3d_10n::calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const {
    return multiplicar<double>(N, material.cond_neuman*factor_integracion);
}

void elem_3d_10n::invertir_nodos(){}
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