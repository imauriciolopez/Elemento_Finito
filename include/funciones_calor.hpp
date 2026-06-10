#ifndef FUNCIONES_CALOR_HPP
#define FUNCIONES_CALOR_HPP

#include "../include/utils.hpp"
#include <iostream>
#include <vector>
#include <cmath>
#include <stdlib.h>
#include <fstream>
#include <tuple>

using namespace std;

void hello_world_funciones();

//1D-----------------------------------------------------------------------------------------------------------------------------
class elem_1d_2n:public elemento{
public:
    //                                                                                                                                                   ┌1 dim
    //                                                                                                                                                   |  ┌2 nodos
    //                                                                                                                                                   |  |     ┌2 ptos de integracion de funciones de forma
    //                                                                                                                                                   |  |     |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_1d_2n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(1, 2, 1, 2, 1, "lineal", "lagrangiana"){
        nodos=nodos_;//                                                                                                                                        | grados de libertad
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;

    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_1d_3n:public elemento{
public:
    //                                                                                                                         ┌1 dim
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌3 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌2 pto de integracion de derivadas de funciones de forma
    elem_1d_3n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(1, 3, 1, 3, 2, "lineal", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, 0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;

    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_1d_4n:public elemento{
public:
    //                                                                                                                         ┌1 dim
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌2 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌2 pto de integracion de derivadas de funciones de forma
    elem_1d_4n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(1, 3, 1, 2, 2, "lineal", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, -0.33, 0.33, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

//2D-----------------------------------------------------------------------------------------------------------------------------
class elem_2d_3n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_3n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 3, 1, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_2d_6n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_6n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 6, 1, 3, 3, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {0.5, 0}, {1, 0}, {0.5, 0.5}, {0, 1}, {0, 0.5}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo 

class elem_2d_4n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_4n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 4, 1, 4, 4, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo 

class elem_2d_8n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌8 nodos
    //                                                                                                                         |  |  ┌9 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌9 ptos de integracion de derivadas de funciones de forma
    elem_2d_8n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 8, 1, 9, 9, "cuadrangular", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, -1}, {0, -1}, {1, -1},
                                                           {1,   0},          {1,  1},
                                                           {0,   1}, {-1, 1}, {-1, 0}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_2d_9n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_9n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 3, 1, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

class elem_2d_12n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_12n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 3, 1, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

class elem_2d_16n:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_16n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(2, 3, 1, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

//3D-----------------------------------------------------------------------------------------------------------------------------
class elem_3d_4n:public elemento{
public:
    //                                                                                                                         ┌3 dims
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_3d_4n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(3, 4, 1, 1, 1, "tetrahedrica", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_3d_10n:public elemento{
public:
    //                                                                                                                         ┌3 dims
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌4 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌4 pto de integracion de derivadas de funciones de forma
    elem_3d_10n(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, double cond_neumann_=0.0):elemento(3, 10, 1, 4, 4, "tetrahedrica", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman=cond_neumann_;
        problema="Calor";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.5, 0, 0}, {0.5, 0.5, 0}, {0, 0.5, 0}, {0, 0, 0.5}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

#endif