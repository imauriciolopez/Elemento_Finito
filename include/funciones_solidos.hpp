#ifndef FUNCIONES_SOLIDOS_HPP
#define FUNCIONES_SOLIDOS_HPP

#include "../include/utils.hpp"
#include <iostream>
#include <vector>
#include <cmath>
#include <stdlib.h>
#include <fstream>
#include <tuple>
#include <algorithm>

using namespace std;

//1D-----------------------------------------------------------------------------------------------------------------------------
class elem_1d_2n_solido:public elemento{
public:
    //                                                                                                                                                   ┌1 dim
    //                                                                                                                                                   |  ┌2 nodos
    //                                                                                                                                                   |  |     ┌2 ptos de integracion de funciones de forma
    //                                                                                                                                                   |  |     |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_1d_2n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(1, 2, n_grados_de_libertad, 2, 1, "lineal", "lagrangiana"){
        nodos=nodos_;//                                                                                                                                        | grados de libertad
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }

        material.D=D;
        material.cond_neuman_=cond_neumann_;

        nodos_posiciones_naturales=vector<vector<double> >{{-1, 1}};
        problema="Sólidos";
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_1d_3n_solido:public elemento{
public:
    //                                                                                                                         ┌1 dim
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌3 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌2 pto de integracion de derivadas de funciones de forma
    elem_1d_3n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(1, 3, n_grados_de_libertad, 3, 2, "lineal", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }


        material.D=D;
        material.cond_neuman_=cond_neumann_;

        nodos_posiciones_naturales=vector<vector<double> >{{-1, 0, 1}};
        problema="Sólidos";
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_1d_4n_solido:public elemento{
public:
    //                                                                                                                         ┌1 dim
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌2 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌2 pto de integracion de derivadas de funciones de forma
    elem_1d_4n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(1, 3, n_grados_de_libertad, 2, 2, "lineal", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman_=cond_neumann_;

        nodos_posiciones_naturales=vector<vector<double> >{{-1, -0.33, 0.33, 1}};
        problema="Sólidos";
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

//2D-----------------------------------------------------------------------------------------------------------------------------
class elem_2d_3n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_3n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 3, n_grados_de_libertad, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;

        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }

        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;

    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_2d_6n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_6n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 6, n_grados_de_libertad, 3, 3, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        

        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {0.5, 0}, {1, 0}, {0.5, 0.5}, {0, 1}, {0, 0.5}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo 

class elem_2d_4n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_4n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 4, n_grados_de_libertad, 4, 4, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }


        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo 

class elem_2d_8n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌8 nodos
    //                                                                                                                         |  |  ┌9 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌9 ptos de integracion de derivadas de funciones de forma
    elem_2d_8n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 8, n_grados_de_libertad, 9, 9, "cuadrangular", "lagrangiana"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }

        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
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

class elem_2d_9n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_9n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 3, n_grados_de_libertad, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }


        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

class elem_2d_12n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_12n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 3, n_grados_de_libertad, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

class elem_2d_16n_solido:public elemento{
public:
    //                                                                                                                         ┌2 dims
    //                                                                                                                         |  ┌3 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_2d_16n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(2, 3, n_grados_de_libertad, 1, 1, "triangular", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0}, {1, 0}, {0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};

//3D-----------------------------------------------------------------------------------------------------------------------------
class elem_3d_4n_solido:public elemento{
public:
    //                                                                                                                         ┌3 dims
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌1 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌1 pto de integracion de derivadas de funciones de forma
    elem_3d_4n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(3, 4, n_grados_de_libertad, 1, 1, "tetrahedrica", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }

        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
        nodos_posiciones_naturales=vector<vector<double> >{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    }
    void invertir_nodos() override;
    vector<double> calcular_fuerzas_nodales(const vector<double>& N, double factor_integracion) const override;
    
    vector<vector<double> > crear_matriz_B(const vector<vector<double> >& dN_espacial) const override;

    vector<double> Ns(const vector<double> rho) const override;

    vector<vector<double> > DNs(const vector<double> rho, bool transposicion=true) const override;
};
//listo

class elem_3d_10n_solido:public elemento{
public:
    //                                                                                                                         ┌3 dims
    //                                                                                                                         |  ┌4 nodos
    //                                                                                                                         |  |  ┌4 ptos de integracion de funciones de forma
    //                                                                                                                         |  |  |  ┌4 pto de integracion de derivadas de funciones de forma
    elem_3d_10n_solido(vector<int> indices, vector<struct nodo*> nodos_, int n_grados_de_libertad, vector<vector<double> > D, vector<double> cond_neumann_={}):elemento(3, 10, n_grados_de_libertad, 4, 4, "tetrahedrica", "simplejo"){
        nodos=nodos_;
        nodos_posiciones=vector<vector<double> >(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
        material.D=D;
        material.cond_neuman_=cond_neumann_;
        problema="Sólidos";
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