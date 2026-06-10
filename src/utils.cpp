#include "../include/utils.hpp"

#include <tuple>
#include <iostream>
#include <iomanip>
#include <random>
#include <ctime>
#include <cstring>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <omp.h>
#include <fstream>

#include <Eigen/Dense>

void hello_world_utils(){
    cout<<"Hello, world! (utils)"<<endl;
}

void elemento::verificar_y_corregir_orientacion(const vector<double>& centro_natural) {
    // Se obtiene el determinante del Jacobiano (asumiendo que es el primer elemento de la tupla)
    double detJ=get<0>(crear_J(centro_natural));
    if(detJ<0.0){
        cout<<"AQUI ALGO MAL"<<endl;
        invertir_nodos();
        //Reactualizar posiciones físicas de los nodos
        for(int i=0;i<n_nodos;i++){
            nodos_posiciones[i]=nodos[i]->posicion;
        }
    }
    else{
        cout<<"AQUI ALGO BIEN "<<detJ<<endl;
    }
}

vector<vector<double> > D_solido(double E, double v, int n){
    if(n==1){
        return vector<vector<double> > (1, vector<double>(1, E));
    }
    else if(n==3){
        double den=E/(1-pow(v, 2.0));
        vector<vector<double> > res(3, vector<double>(3, 0.0));
        res[0][0]=1*den;
        res[0][1]=v*den;
        res[1][0]=v*den;
        res[1][1]=1*den;

        res[2][2]=(1.0-v)/2.0;
        res[2][2]*=den;

        return res;
    }
    else if(n==6){
        double den=E/((1.0+v)*(1.0-2.0*v));
        vector<vector<double> > res(6, vector<double>(6, 0.0));
        res[0][0]=(1.0-v)*den;
        res[0][1]=v*den;
        res[0][2]=v*den;
        res[1][0]=v*den;
        res[1][1]=(1.0-v)*den;
        res[1][2]=v*den;
        res[2][0]=v*den;
        res[2][1]=v*den;
        res[2][2]=(1.0-v)*den;

        res[3][3]=(1.0-2.0*v)/2.0;
        res[4][4]=(1.0-2.0*v)/2.0;
        res[5][5]=(1.0-2.0*v)/2.0;

        res[3][3]*=den;
        res[4][4]*=den;
        res[5][5]*=den;

        return res;
    }
    else{
        return vector<vector<double> >{{}};
    }
}

vector<double> factorizacion_choleski_llt(vector<vector<double> > arri, vector<double> vect) {
    int i, j, k, n, n_elements=arri.size();
    double suma;

    vector<vector<double> > mat(n_elements, vector<double>(n_elements, 0.0));
    vector<double> be(n_elements, 0.0);
    vector<double> salida(n_elements, 0.0);
    
    for(i=0;i<n_elements;i++){
        for(j=0;j<=i;j++){
            suma=0.0;
            for(k=0;k<j;k++){
                suma+=mat[i][k]*mat[j][k];
            }
            if(i==j){
                if(arri[i][i]-suma<0){
                    cout<<"EEEERRRRROR"<<endl;
                    cout<<i<<endl;
                    cout<<j<<endl;
                    cout<<arri[i][i]-suma<<endl;
                    cout<<n_elements<<endl;
                }
                mat[i][j]=sqrt(arri[i][i]-suma);
            }
            else{
                mat[i][j]=(arri[i][j]-suma)/mat[j][j];
            }
        }
    }

    for(i=0;i<n_elements;i++){
        suma=0.0;
        for(j=0;j<i;j++){
            suma+=mat[i][j]*be[j];
        }
        be[i]=(vect[i]-suma)/mat[i][i];
    }

    for(i=n_elements-1;i>=0;i--){
        suma=0.0;
        for(j=i+1;j<n_elements;j++){
            suma+=mat[j][i]*salida[j];
        }
        salida[i]=(be[i]-suma)/mat[i][i];
    }

    return salida;
}

tuple<vector<vector<double> >, vector<double> > puntos_pesos_gauss(int n, string geo, string interpolacion){
    //FORMATO:                     PUNTO               PESO
    if(geo=="lineal"){
        //obtenidas de https://pomax.github.io/bezierinfo/legendre-gauss.html
        switch(n){
            case(1):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{0.0               }};
                vector<double>          elem_2{               2.0               };
                return make_tuple(elem_1, elem_2);
            }
            case(2):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.5773502691896257}, 
                                                vector<double>{-0.5773502691896257}};
                //elem 2
                vector<double>          elem_2{ 1.0               , 
                                                1.0               };
                return make_tuple(elem_1, elem_2);
            }
            case(3):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.0000000000000000},
                                                vector<double>{ 0.7745966692414834}, 
                                                vector<double>{-0.7745966692414834}};
                //elem 2
                vector<double> elem_2{ 0.8888888888888888,
                                        0.5555555555555556, 
                                        0.5555555555555556};
                return make_tuple(elem_1, elem_2);
            }
            case(4):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.3399810435848563}, 
                                                vector<double>{-0.3399810435848563},  
                                                vector<double>{ 0.8611363115940526}, 
                                                vector<double>{-0.8611363115940526}};
                //elem 2
                vector<double> elem_2{0.6521451548625461, 
                                        0.6521451548625461,
                                        0.3478548451374538, 
                                        0.3478548451374538};
                return make_tuple(elem_1, elem_2);
            }
            case(5):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.0               },  
                                                vector<double>{ 0.5384693101056831}, 
                                                vector<double>{-0.5384693101056831},  
                                                vector<double>{ 0.9061798459386640}, 
                                                vector<double>{-0.9061798459386640}};
                //elem 2
                vector<double> elem_2{0.5688888888888889, 
                                        0.4786286704993665,
                                        0.4786286704993665,
                                        0.2369268850561891,
                                        0.2369268850561891};
                return make_tuple(elem_1, elem_2);
            }
            case(6):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.6612093864662645},
                                                vector<double>{-0.6612093864662645},
                                                vector<double>{ 0.2386191860831969},
                                                vector<double>{-0.2386191860831969},
                                                vector<double>{ 0.9324695142031521},
                                                vector<double>{-0.9324695142031521}};
                //elem 2
                vector<double> elem_2{ 0.3607615730481386,
                                        0.3607615730481386,
                                        0.4679139345726910,
                                        0.4679139345726910,
                                        0.1713244923791704,
                                        0.1713244923791704};
                return make_tuple(elem_1, elem_2);
            }
            case(7):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.0               },
                                                vector<double>{ 0.4058451513773972},
                                                vector<double>{-0.4058451513773972},
                                                vector<double>{ 0.7415311855993945},
                                                vector<double>{-0.7415311855993945},
                                                vector<double>{ 0.9491079123427585},
                                                vector<double>{-0.9491079123427585}};
                //elem 2
                vector<double> elem_2{ 0.4179591836734694,
                                        0.3818300505051189,
                                        0.3818300505051189,
                                        0.2797053914892766,
                                        0.2797053914892766,
                                        0.1294849661688697,
                                        0.1294849661688697};
                return make_tuple(elem_1, elem_2);
            }
            case(8):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.1834346424956498},
                                                vector<double>{-0.1834346424956498},
                                                vector<double>{ 0.5255324099163290},
                                                vector<double>{-0.5255324099163290},
                                                vector<double>{ 0.7966664774136267},
                                                vector<double>{-0.7966664774136267},
                                                vector<double>{ 0.9602898564975363},
                                                vector<double>{-0.9602898564975363}};
                //elem 2
                vector<double> elem_2{ 0.3626837833783620,
                                        0.3626837833783620,
                                        0.3137066458778873,
                                        0.3137066458778873,
                                        0.2223810344533745,
                                        0.2223810344533745,
                                        0.1012285362903763,
                                        0.1012285362903763};
                return make_tuple(elem_1, elem_2);
            }
            case(9):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.0000000000000000},
                                                vector<double>{ 0.8360311073266358},
                                                vector<double>{-0.8360311073266358},
                                                vector<double>{ 0.9681602395076261},
                                                vector<double>{-0.9681602395076261},
                                                vector<double>{ 0.3242534234038089},
                                                vector<double>{-0.3242534234038089},
                                                vector<double>{ 0.6133714327005904},
                                                vector<double>{-0.6133714327005904}};
                //elem 2
                vector<double> elem_2{ 0.3302393550012598,
                                        0.1806481606948574,
                                        0.1806481606948574,
                                        0.0812743883615744,
                                        0.0812743883615744,
                                        0.3123470770400029,
                                        0.3123470770400029,
                                        0.2606106964029354,
                                        0.2606106964029354};
                return make_tuple(elem_1, elem_2);
            }
            case(10):{
                //elem 1
                vector<vector<double> > elem_1{vector<double>{ 0.1488743389816312},
                                                vector<double>{-0.1488743389816312},
                                                vector<double>{ 0.4333953941292472},
                                                vector<double>{-0.4333953941292472},
                                                vector<double>{ 0.6794095682990244},
                                                vector<double>{-0.6794095682990244},
                                                vector<double>{ 0.8650633666889845},
                                                vector<double>{-0.8650633666889845},
                                                vector<double>{ 0.9739065285171717},
                                                vector<double>{-0.9739065285171717}};
                //elem 2
                vector<double> elem_2{ 0.2955242247147529,
                                        0.2955242247147529,
                                        0.2692667193099963,
                                        0.2692667193099963,
                                        0.2190863625159820,
                                        0.2190863625159820,
                                        0.1494513491505806,
                                        0.1494513491505806,
                                        0.0666713443086881,
                                        0.0666713443086881};
                return make_tuple(elem_1, elem_2);
            }
            default:{return make_tuple(vector<vector<double> >{{}}, vector<double>{});}
        }
    }
    else if(geo=="triangular"){
        //obtenidas de https://people.sc.fsu.edu/~jburkardt/datasets/quadrature_rules_tri/quadrature_rules_tri.html
        switch(n){
            case(1):{
                vector<vector<double> >elem_1{vector<double>{0.33333333333333333333, 0.33333333333333333333}};
                vector<double> elem_2{1.00000000000000000000};
                return make_tuple(elem_1, elem_2);
            }
            case(3):{//STRANG1
                vector<vector<double> >elem_1{vector<double>{0.66666666666666666667,  0.16666666666666666667},
                                              vector<double>{0.16666666666666666667,  0.66666666666666666667},
                                              vector<double>{0.16666666666666666667,  0.16666666666666666667}};
                vector<double> elem_2{0.33333333333333333333,
                                      0.33333333333333333333,
                                      0.33333333333333333333};
                return make_tuple(elem_1, elem_2);
            }
            case(4):{
                vector<vector<double> >elem_1{vector<double>{0.33333333333333333333,  0.33333333333333333333},
                                              vector<double>{0.60000000000000000000,  0.20000000000000000000},
                                              vector<double>{0.20000000000000000000,  0.60000000000000000000},
                                              vector<double>{0.20000000000000000000,  0.20000000000000000000}};
                vector<double> elem_2{-0.56250000000000000000,
                                       0.52083333333333333333,
                                       0.52083333333333333333,
                                       0.52083333333333333333};
                return make_tuple(elem_1, elem_2);
            }
            case(6):{//STRANG4
                vector<vector<double> >elem_1{vector<double>{0.659027622374092,  0.231933368553031},
                                              vector<double>{0.659027622374092,  0.109039009072877},
                                              vector<double>{0.231933368553031,  0.659027622374092},
                                              vector<double>{0.231933368553031,  0.109039009072877},
                                              vector<double>{0.109039009072877,  0.659027622374092},
                                              vector<double>{0.109039009072877,  0.231933368553031}};
                vector<double> elem_2{0.16666666666666666667,
                                      0.16666666666666666667,
                                      0.16666666666666666667,
                                      0.16666666666666666667,
                                      0.16666666666666666667,
                                      0.16666666666666666667};
                return make_tuple(elem_1, elem_2);
            }
            case(7):{//STRANG6
                vector<vector<double> >elem_1{vector<double>{0.333333333333333,  0.333333333333333},
                                              vector<double>{0.736712498968435,  0.237932366472434},
                                              vector<double>{0.736712498968435,  0.025355134551932},
                                              vector<double>{0.237932366472434,  0.736712498968435},
                                              vector<double>{0.237932366472434,  0.025355134551932},
                                              vector<double>{0.025355134551932,  0.736712498968435},
                                              vector<double>{0.025355134551932,  0.237932366472434}};
                vector<double> elem_2{0.375000000000000,
                                      0.104166666666667,
                                      0.104166666666667,
                                      0.104166666666667,
                                      0.104166666666667,
                                      0.104166666666667,
                                      0.104166666666667};
                return make_tuple(elem_1, elem_2);
            }
            case(9):{//STRANG8
                vector<vector<double> >elem_1{vector<double>{0.124949503233232,  0.437525248383384},
                                              vector<double>{0.437525248383384,  0.124949503233232},
                                              vector<double>{0.437525248383384,  0.437525248383384},
                                              vector<double>{0.797112651860071,  0.165409927389841},
                                              vector<double>{0.797112651860071,  0.037477420750088},
                                              vector<double>{0.165409927389841,  0.797112651860071},
                                              vector<double>{0.165409927389841,  0.037477420750088},
                                              vector<double>{0.037477420750088,  0.797112651860071},
                                              vector<double>{0.037477420750088,  0.165409927389841}};
                vector<double> elem_2{0.205950504760887,
                                      0.205950504760887,
                                      0.205950504760887,
                                      0.063691414286223,
                                      0.063691414286223,
                                      0.063691414286223,
                                      0.063691414286223,
                                      0.063691414286223,
                                      0.063691414286223};
                return make_tuple(elem_1, elem_2);
            }
            default:{return make_tuple(vector<vector<double> >{{}}, vector<double>{});}
        }
    }
    else if(geo=="cuadrangular"){ 
        //obtenidas combinando en 2D los pesos y puntos de 1D
        switch(n){
            case(1):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]}};
                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0]};
                return make_tuple(elem_1, elem_2);
            }
            case(2):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0]};
                return make_tuple(elem_1, elem_2);
            }
            case(3):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(3, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0]};
                return make_tuple(elem_1, elem_2);
            }
            case(4):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[1][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[1]};
                return make_tuple(elem_1, elem_2);
            }
            case(5):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(5, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[4][0], (get<0>(p_2))[0][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[4]*(get<1>(p_2))[0]};
                return make_tuple(elem_1, elem_2);
            }
            case(6):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(3, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[1][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[1]};
                return make_tuple(elem_1, elem_2);
            }
            case(7):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(7, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(1, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[4][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[5][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[6][0], (get<0>(p_2))[0][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[4]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[5]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[6]*(get<1>(p_2))[0]};
                return make_tuple(elem_1, elem_2);
            }
            case(8):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(4, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[1][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[1]};
                return make_tuple(elem_1, elem_2);
            }
            case(9):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(3, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(3, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[2][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[2][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[2][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[1][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[2],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[2],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[2],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[1]};
                return make_tuple(elem_1, elem_2);
            }
            case(10):{
                tuple<vector<vector<double> >, vector<double> > p_1=puntos_pesos_gauss(5, "lineal", "lagrangiana");
                tuple<vector<vector<double> >, vector<double> > p_2=puntos_pesos_gauss(2, "lineal", "lagrangiana");
                vector<vector<double> > elem_1{{(get<0>(p_1))[0][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[4][0], (get<0>(p_2))[0][0]},
                                                {(get<0>(p_1))[4][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[3][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[2][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[1][0], (get<0>(p_2))[1][0]},
                                                {(get<0>(p_1))[0][0], (get<0>(p_2))[1][0]}};

                vector<double>          elem_2{(get<1>(p_1))[0]*(get<1>(p_2))[0], 
                                                (get<1>(p_1))[1]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[4]*(get<1>(p_2))[0],
                                                (get<1>(p_1))[4]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[3]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[2]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[1]*(get<1>(p_2))[1],
                                                (get<1>(p_1))[0]*(get<1>(p_2))[1]};
                return make_tuple(elem_1, elem_2);
            }
            default:{return make_tuple(vector<vector<double> >{{}}, vector<double>{});}
        }

    }  
    else if(geo=="tetrahedrica"){
        switch(n){//obtenidas de https://people.sc.fsu.edu/~jburkardt/datasets/quadrature_rules_tet/quadrature_rules_tet.html
            case(1):{//keast0
                vector<vector<double> >elem_1{vector<double>{0.2500000000000000,  0.2500000000000000,  0.2500000000000000}};
                vector<double> elem_2{1.0000000000000000};
                return make_tuple(elem_1, elem_2);
            }
            case(4):{//keast1
                vector<vector<double> >elem_1{vector<double>{0.5854101966249685,  0.1381966011250105,  0.1381966011250105},
                                              vector<double>{0.1381966011250105,  0.1381966011250105,  0.1381966011250105},
                                              vector<double>{0.1381966011250105,  0.1381966011250105,  0.5854101966249685},
                                              vector<double>{0.1381966011250105,  0.5854101966249685,  0.1381966011250105}};
                vector<double> elem_2{0.250000000000000000,
                                      0.250000000000000000,
                                      0.250000000000000000,
                                      0.250000000000000000};
                return make_tuple(elem_1, elem_2);
            }
            case(5):{//keast2
                vector<vector<double> >elem_1{vector<double>{0.2500000000000000,  0.2500000000000000,  0.2500000000000000},
                                              vector<double>{0.5000000000000000,  0.1666666666666667,  0.1666666666666667},
                                              vector<double>{0.1666666666666667,  0.1666666666666667,  0.1666666666666667},
                                              vector<double>{0.1666666666666667,  0.1666666666666667,  0.5000000000000000},
                                              vector<double>{0.1666666666666667,  0.5000000000000000,  0.1666666666666667}};
                vector<double> elem_2{-0.8000000000000000,
                                       0.4500000000000000,
                                       0.4500000000000000,
                                       0.4500000000000000,
                                       0.4500000000000000};
                return make_tuple(elem_1, elem_2);
            }
            case(10):{//keast3
                vector<vector<double> >elem_1{vector<double>{0.5684305841968444,  0.1438564719343852,  0.1438564719343852},
                                              vector<double>{0.1438564719343852,  0.1438564719343852,  0.1438564719343852},
                                              vector<double>{0.1438564719343852,  0.1438564719343852,  0.5684305841968444},
                                              vector<double>{0.1438564719343852,  0.5684305841968444,  0.1438564719343852},
                                              vector<double>{0.0000000000000000,  0.5000000000000000,  0.5000000000000000},
                                              vector<double>{0.5000000000000000,  0.0000000000000000,  0.5000000000000000},
                                              vector<double>{0.5000000000000000,  0.5000000000000000,  0.0000000000000000},
                                              vector<double>{0.5000000000000000,  0.0000000000000000,  0.0000000000000000},
                                              vector<double>{0.0000000000000000,  0.5000000000000000,  0.0000000000000000},
                                              vector<double>{0.0000000000000000,  0.0000000000000000,  0.5000000000000000}};
                vector<double> elem_2{0.2177650698804054,
                                      0.2177650698804054,
                                      0.2177650698804054,
                                      0.2177650698804054,
                                      0.0214899534130631,
                                      0.0214899534130631,
                                      0.0214899534130631,
                                      0.0214899534130631,
                                      0.0214899534130631,
                                      0.0214899534130631};
                return make_tuple(elem_1, elem_2);
            }
            default:{return make_tuple(vector<vector<double> >{{}}, vector<double>{});}
        }
    }
    else if(geo=="piramidal"){
        return make_tuple(vector<vector<double> >{{}}, vector<double>{});
    }
    else{
        return make_tuple(vector<vector<double> >{{}}, vector<double>{});
    }
}

tuple<double, vector<vector<double> > > invertir_matriz_eigen(const vector<vector<double> >& input, double toler, bool det){
    int n=input.size();
    int m=input[0].size();

    Eigen::MatrixXd mat(n, m);
    for(int i=0;i<n;i++) for(int j=0;j<m;j++) mat(i, j)=input[i][j];

    if(det) return make_tuple(mat.determinant(), vector<vector<double> >{{}});

    //Calcula la pseudoinversa de Moore-Penrose mediante descomposición ortogonal completa
    //Este caso funciona para matrices cuadradas o rectangulares
    Eigen::MatrixXd pinv=mat.completeOrthogonalDecomposition().pseudoInverse();

    vector<vector<double> > resultado(pinv.rows(), vector<double>(pinv.cols()));
    for(int i=0;i<pinv.rows();i++) for(int j=0;j<pinv.cols();j++) resultado[i][j]=pinv(i, j);

    if(n==m) return make_tuple(mat.determinant(), resultado);
    // Calculamos los valores singulares (SVD)
    // Son los mismos valores que se usan para la pseudoinversa
    Eigen::VectorXd s = mat.bdcSvd().singularValues();
    
    // El "determinante" de una matriz rectangular es el producto de sus valores singulares
    double prod = 1.0;
    for(int i = 0; i < s.size(); ++i) {
        // Tolerancia: ignoramos valores singulares cercanos a cero
        if(s(i) > 1e-12) prod *= s(i);
    }
    return make_tuple(prod, resultado);
}

tuple<double, vector<vector<double> >, vector<vector<double> > > elemento::crear_J(vector<double> rho) const{
    vector<vector<double> > J=multiplicar<double>(DNs(rho, true), nodos_posiciones);
    
    tuple<double, vector<vector<double> > > det_J_inv=invertir_matriz_eigen(J);

    /*
    cout<<"-----------x-------------"<<endl;
    for(int i=0;i<J.size();i++){
        for(int j=0;j<J[i].size();j++){
            cout<<J[i][j]<<", ";
        }
        cout<<endl;
    }
    cout<<"-----------o-------------"<<endl;
    for(int i=0;i<get<1>(det_J_inv).size();i++){
        for(int j=0;j<get<1>(det_J_inv)[i].size();j++){
            cout<<get<1>(det_J_inv)[i][j]<<", ";
        }
        cout<<endl;
    }
    cout<<"-----------I-------------"<<endl;
    */
   
    return make_tuple(get<0>(det_J_inv), J, get<1>(det_J_inv));
}

vector<vector<double> > elemento::matriz_rigidez_elemental() const{
    //k = \sum_p B^T D B det|J| w_p
    //                          ┌recibimos todos los puntos de gauss y sus pesos
    tuple<vector<vector<double> >, vector<double> > g_q=puntos_pesos_gauss(n_ptos_gauss_rigidez, geometria, interpolacion);
    
    int total_dof=n_nodos*n_grados_de_libertad;
    //                      ┌inicializamos la matriz k en ceros
    vector<vector<double> > k_local(total_dof, vector<double>(total_dof, 0.0));

    
    //iteramos sobre todos los puntos de gauss
    for(int punto_gauss=0;punto_gauss<n_ptos_gauss_rigidez;punto_gauss++){
        
        //    ┌determinante
        //    |       ┌jacobiano               ┌inversa jacobiano              ┌calculamos "de golpe" el jacobiano, su inversa y su determinante
        tuple<double, vector<vector<double> >, vector<vector<double> > > inf_J=crear_J(get<0>(g_q)[punto_gauss]);
        /*
        cout<<"-----------x-------------"<<endl;
        for(int i=0;i<get<2>(inf_J).size();i++){
            for(int j=0;j<get<2>(inf_J)[i].size();j++){
                cout<<get<2>(inf_J)[i][j]<<", ";
            }
            cout<<endl;
        }
        cout<<"------------------------"<<endl;
        cout<<endl;
        for(int i=0;i<DNs(get<0>(g_q)[punto_gauss], true).size();i++){
            for(int j=0;j<DNs(get<0>(g_q)[punto_gauss], true)[i].size();j++){
                cout<<DNs(get<0>(g_q)[punto_gauss], true)[i][j]<<", ";
            }
            cout<<endl;
        }
        cout<<"---------o---------------"<<endl;*/

        //                        ┌calculamos las derivadas espaciales 
        //                        |                    ┌inversa del jacobiano
        //                        |                    |               ┌matriz de derivadas
        vector<vector<double> > dN_espacial=multiplicar<double>(get<2>(inf_J), DNs(get<0>(g_q)[punto_gauss], true));
        /*
        cout<<"-----------x-------------"<<endl;
        for(int i=0;i<dN_espacial.size();i++){
            for(int j=0;j<dN_espacial[i].size();j++){
                cout<<dN_espacial[i][j]<<", ";
            }
            cout<<endl;
        }
        */
        //                     ┌calculamos la matriz B
        vector<vector<double>> B=crear_matriz_B(dN_espacial);
        
        /*
        cout<<"-----------x-------------"<<endl;
        for(int i=0;i<B.size();i++){
            for(int j=0;j<B[i].size();j++){
                cout<<B[i][j]<<", ";
            }
            cout<<endl;
        }
        cout<<"-----------o-------------"<<endl;
        
        for(int i=0;i<material.D.size();i++){
            for(int j=0;j<material.D[i].size();j++){
                cout<<material.D[i][j]<<", ";
            }
            cout<<endl;
        }
        cout<<"-----------i-------------"<<endl;
        */

        //                      ┌calculamos el producto D B
        vector<vector<double> > D_B=multiplicar<double>(material.D, B);
        //                      ┌calculamos el producto B_T D B
        vector<vector<double> > B_T_D_B=multiplicar<double>(transpuesta<double>(B), D_B);
        //                      ┌calculamos el producto B_T D B det|J| w_p
        vector<vector<double> > B_T_D_B_detJ_W=multiplicar<double>(B_T_D_B, fabs(get<0>(inf_J))*get<1>(g_q)[punto_gauss]);

        //sumamos punto por punto la matriz K obtenida a la matriz de rigidez elemental
        for(int i=0;i<total_dof;i++){
            for(int j=0;j<total_dof;j++){
                k_local[i][j]+=B_T_D_B_detJ_W[i][j];
            }
        }
    }
    
    //regresamos la matriz de rigidez elemental ya formada
    return k_local;
}

vector<double> elemento::vector_fuerza_elemental() const{
    //f = \sum_p N^T Q det|J| w_p

    //                          ┌recibimos todos los puntos de gauss y sus pesos
    tuple<vector<vector<double> >, vector<double> > g_q=puntos_pesos_gauss(n_ptos_gauss_fuerza, geometria, interpolacion);

    int total_dof=n_nodos*n_grados_de_libertad;
    //                      ┌inicializamos el vector de fuerza elemental en ceros
    vector<double> f_local(total_dof, 0.0);
    
   for(int punto_gauss=0;punto_gauss<n_ptos_gauss_fuerza;punto_gauss++){
        
        vector<double> N=Ns(get<0>(g_q)[punto_gauss]);

        tuple<double, vector<vector<double> >, vector<vector<double> > > inf_J=crear_J(get<0>(g_q)[punto_gauss]);

        double factor_integracion=fabs(get<0>(inf_J))*get<1>(g_q)[punto_gauss];

        vector<double> N_T_Q=calcular_fuerzas_nodales(N, factor_integracion);

        //sumamos elemento por elemento la matriz K obtenida a la matriz de rigidez elemental
        for(int i=0;i<total_dof;i++){
            f_local[i]+=N_T_Q[i];
        }
    }

    return f_local;
}

vector<vector<double> > elemento::flujo_elemental(vector<double> T) const{
    //q = - D B T

    //primero conseguimos las temperaturas de los nodos del elemento
    vector<double> T_e(n_nodos);
    for(int i=0;i<n_nodos;i++) T_e[i]=T[nodos[i]->id];

    //                          ┌recibimos todos los puntos de gauss y sus pesos (en este caso solo vamos a usar los puntos, no los pesos)
    tuple<vector<vector<double> >, vector<double> > g_q=puntos_pesos_gauss(n_ptos_gauss_rigidez, geometria, interpolacion);
    //                      ┌inicializamos la matriz de los flujos en ceros
    vector<vector<double> > flujos(n_ptos_gauss_rigidez, vector<double>(n_dims, 0.0));

    
    //iteramos sobre todos los puntos de gauss
    for(int punto_gauss=0;punto_gauss<n_ptos_gauss_rigidez;punto_gauss++){
        //    ┌determinante
        //    |       ┌jacobiano               ┌inversa jacobiano              ┌calculamos "de golpe" el jacobiano, su inversa y su determinante
        tuple<double, vector<vector<double> >, vector<vector<double> > > inf_J=crear_J(get<0>(g_q)[punto_gauss]);
                
        //                        ┌calculamos la matriz B
        //                        |                    ┌inversa del jacobiano
        //                        |                    |               ┌matriz de derivadas
        vector<vector<double> > B=multiplicar<double>(get<2>(inf_J), DNs(get<0>(g_q)[punto_gauss], true));
        
        //                      ┌calculamos el producto D B
        vector<vector<double> > D_B=multiplicar<double>(material.D, B);

        //                      ┌calculamos el producto D B T
        vector<double> D_B_T=multiplicar<double>(D_B, T_e);

        //                      ┌cobtenemos q
        vector<double> q=multiplicar<double>(D_B_T, -1.0);

        for(int i=0;i<n_dims;i++){
            flujos[punto_gauss][i]=q[i];
        }
    }
    
    //una vez calculados los flujos por punto de gauss, vamos a asociarlos con el nodo que tenga mas cercano
    //los flujos en cada nodo van a ser el promedio de todos los flujos calculados en el nodo, en los siguientes casos:
    //no hay la misma cantidad de nodos a puntos de gauss (para integrar la matriz de rigidez)
    //algún punto de gauss es equidistante a algun nodo

    bool promedios=(n_ptos_gauss_rigidez!=n_nodos)?(true):(false);
    vector<vector<double> > flujo_asociado_al_nodo(n_nodos, vector<double>(n_dims, 0.0));
    
    if(!promedios){
        for(int i=0;i<n_ptos_gauss_rigidez;i++){
            double min=9.0;
            int nodo_correcto=-1;
            for(int j=0;j<n_nodos;j++){
                double dist=0.0;
                for(int k=0;k<n_dims;k++){
                    dist+=pow((get<0>(g_q)[j][k]-nodos_posiciones_naturales[k][j]), 2);
                }
                if(dist<=min){ 
                    if(dist==min){
                        promedios=true;
                        break;
                    }
                    else{
                        min=dist;
                        nodo_correcto=j;
                    }
                }
            }
            if(nodo_correcto==-1){
                //en caso de que ningún nodo haya sido seleccionado, hubo un error desconocido
                promedios=true;
                break;
            }
            else{
                for(int k=0;k<n_dims;k++){
                    flujo_asociado_al_nodo[nodo_correcto][k]=flujos[i][k];
                }
            }
            if(promedios) break;
        }
    }
    else{
        vector<double> suma_flujos(n_dims, 0.0);
        for(int i=0;i<flujos.size();i++){
            for(int k=0;k<n_dims;k++){
                suma_flujos[k]+=flujos[i][k];
            }
        }
        for(int k=0;k<n_dims;k++){
            suma_flujos[k]/=(double)(flujos.size());
        }
        for(int i=0;i<n_nodos;i++){
            for(int k=0;k<n_dims;k++){
                flujo_asociado_al_nodo[i][k]=suma_flujos[k];
            }
        }
    }

    //regresamos los flujos asociados a los nodos
    return flujo_asociado_al_nodo;
    //return flujos;
}

vector<vector<double> > elemento::matriz_masa_elemental() const{
    //k = \sum_p B^T D B det|J| w_p
    //                          ┌recibimos todos los puntos de gauss y sus pesos
    tuple<vector<vector<double> >, vector<double> > g_q=puntos_pesos_gauss(n_ptos_gauss_rigidez, geometria, interpolacion);
    //                      ┌inicializamos la matriz k en ceros
    vector<vector<double> > m_local(n_nodos, vector<double>(n_nodos, 0.0));

    //iteramos sobre todos los puntos de gauss
    for(int punto_gauss=0;punto_gauss<n_ptos_gauss_rigidez;punto_gauss++){

        vector<double> N=Ns(get<0>(g_q)[punto_gauss]);

        vector<vector<double> > N_T=transpuesta<double>(N);
        vector<vector<double> > N_=transpuesta<double>(transpuesta<double>(N));

        vector<vector<double> > M=multiplicar<double>(N_, N_T);

        for(int i=0;i<n_nodos;i++){
            for(int j=0;j<n_nodos;j++){
                m_local[i][j]+=M[i][j];
            }
        }
    }
    
    //regresamos la matriz de rigidez elemental ya formada
    return m_local;
}

vector<double> elemento::vector_flujo_elemental(vector<double> T) const{
    //primero conseguimos las temperaturas de los nodos del elemento
    vector<double> T_e(n_nodos);
    for(int i=0;i<n_nodos;i++) T_e[i]=T[nodos[i]->id];

    tuple<vector<vector<double> >, vector<double> > g_q=puntos_pesos_gauss(n_ptos_gauss_rigidez, geometria, interpolacion);

    vector<double> f_local(n_nodos, 0.0);

    for(int punto_gauss=0;punto_gauss<n_ptos_gauss_fuerza;punto_gauss++){
        
        //    ┌determinante
        //    |       ┌jacobiano               ┌inversa jacobiano              ┌calculamos "de golpe" el jacobiano, su inversa y su determinante
        tuple<double, vector<vector<double> >, vector<vector<double> > > inf_J=crear_J(get<0>(g_q)[punto_gauss]);
        
        //                        ┌calculamos la matriz B
        //                        |                    ┌inversa del jacobiano
        //                        |                    |               ┌matriz de derivadas
        vector<vector<double> > B=multiplicar<double>(get<2>(inf_J), DNs(get<0>(g_q)[punto_gauss], true));
        
        //                      ┌calculamos el producto D B
        vector<vector<double> > D_B=multiplicar<double>(material.D, B);
        vector<vector<double> > _D_B=multiplicar<double>(D_B, -1.0);

        vector<double> _D_B_phi=multiplicar<double>(_D_B, T_e);

        for(int i=0;i<n_nodos;i++){
            f_local[i]+=_D_B_phi[i];
        }
    }

    return f_local;
}

void elemento::ver(){
    cout<<"GEO-> "<<geometria<<endl;
    cout<<"INTER-> "<<interpolacion<<endl;
    cout<<"n dims-> "<<n_dims<<endl;
    cout<<"n nodos-> "<<n_nodos<<endl;
    cout<<"n pts gauss vect fuerza-> "<<n_ptos_gauss_fuerza<<endl;
    cout<<"n pts gauss mat rigidez-> "<<n_ptos_gauss_rigidez<<endl;
    cout<<"NODOS:"<<endl;
    for(int i=0;i<n_nodos;i++){
        nodos[i]->ver();
    }
    cout<<"MATERIAL:"<<endl;
    material.ver();
    cout<<"Q: "<<Q<<endl;
    cout<<"MATRIZ POSICIONES:"<<endl;
    for(auto a:nodos_posiciones){
        for(auto b:a){
            cout<<b<<", ";
        }
        cout<<endl;
    }
}

//función legacy que tenía antes, hardcodeada
/*
tuple<double, vector<vector<double> > > invertir_matriz(vector<vector<double> > mat, double toler, bool det){
    //caso matriz cuadrada
    int n=mat.size(), m=mat[0].size();
    if(n>3){
        return make_tuple(0.0, vector<vector<double> >{{}});
    }

    if(det){
        if(n==1) return make_tuple(mat[0][0], vector<vector<double> >{{}}); 
        else if(n==2) return make_tuple(mat[0][0]*mat[1][1]
                                       -mat[0][1]*mat[1][0], 
                                        vector<vector<double> >{{}}); 
        else return make_tuple(mat[0][0]*mat[1][1]*mat[2][2]
                              +mat[0][1]*mat[1][2]*mat[2][0]
                              +mat[0][2]*mat[1][0]*mat[2][1]
                              -mat[0][2]*mat[1][1]*mat[2][0]
                              -mat[0][0]*mat[1][2]*mat[2][1]
                              -mat[0][1]*mat[1][0]*mat[2][2], 
                              vector<vector<double> >{{}}); 
    }

    if(n==m){
        if(n==1){
            return make_tuple(mat[0][0], vector<vector<double> > {{1.0/mat[0][0]}});
        }
        else if(n==2){
            double det=mat[0][0]*mat[1][1]
                      -mat[0][1]*mat[1][0]
                      +toler;//para evitar divisiones entre 0

            return make_tuple(det-toler, vector<vector<double> > {{ mat[1][1]/det, -mat[0][1]/det},
                                                                  {-mat[1][0]/det,  mat[0][0]/det}});
        }
        else{
            double det=mat[0][0]*mat[1][1]*mat[2][2]
                      +mat[0][1]*mat[1][2]*mat[2][0]
                      +mat[0][2]*mat[1][0]*mat[2][1]

                      -mat[0][2]*mat[1][1]*mat[2][0]
                      -mat[0][0]*mat[1][2]*mat[2][1]
                      -mat[0][1]*mat[1][0]*mat[2][2]
                      +toler;//para evitar divisiones entre 0

            return make_tuple(det-toler, vector<vector<double> > {{(mat[1][1]*mat[2][2]-mat[1][2]*mat[2][1])/det, (mat[2][1]*mat[0][2]-mat[0][1]*mat[2][2])/det, (mat[0][1]*mat[1][2]-mat[1][1]*mat[0][2])/det},
                                                                  {(mat[2][0]*mat[1][2]-mat[1][0]*mat[2][2])/det, (mat[0][0]*mat[2][2]-mat[2][0]*mat[0][2])/det, (mat[1][0]*mat[0][2]-mat[0][0]*mat[1][2])/det},
                                                                  {(mat[1][0]*mat[2][1]-mat[2][0]*mat[1][1])/det, (mat[2][0]*mat[0][1]-mat[0][0]*mat[2][1])/det, (mat[0][0]*mat[1][1]-mat[1][0]*mat[0][1])/det}});
        }
    }
    //caso matriz no cuadrada, calculamos pseudo-inversa de moore-penrose

    //esto es util cuando el jacobiano no es cuadrado, y esto pasa cua do se hace una proyección de 2 espacios físicos difenretes
    //por ejemplo, si adaptamos una malla 2D a la superficie de una esfera, el jacobiano sería de tamaño 2x3
    //o mas práctico, si adaptamos una malla 1D a una barra en 2D (posición diagonal), el jacobiano sería 1x2

    else{
        //METODO DE PSEUDOINVERSA

        //caso mas filas que columnas
        //se calcula:
        //A^+= (A_T A)^-1 A^T
        //det=sqrt(det(A_T A))
        if(n>m){
            tuple<double, vector<vector<double> > > inv=invertir_matriz(multiplicar<double>(transpuesta<double>(mat), mat));
            return make_tuple(sqrt(get<0>(inv)), 
                                multiplicar<double>(
                                    get<1>(inv), 
                                    transpuesta<double>(mat)
                                )
                            );
        }
        //caso mas columnas que filas
        //se calcula:
        //A^+= A^T (A A_T)^-1 
        //det=sqrt(det(A A_T))
        else{
            tuple<double, vector<vector<double> > > inv=invertir_matriz(multiplicar<double>(mat, transpuesta<double>(mat)));
            return make_tuple(sqrt(get<0>(inv)), 
                                multiplicar<double>(
                                    transpuesta<double>(mat),
                                    get<1>(inv)
                                )
                            );
        }
    }
}*/


