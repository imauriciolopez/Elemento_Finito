#include "../include/funciones_calor.hpp"
#include "../include/utils.hpp"
#include "../include/gid_coupler.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <stdlib.h>
#include <tuple>
#include <fstream>
#include <unistd.h>

using namespace std;

int main(int argc, char *argv[]){
    if(argc<2){
        cout<<"NO HAY SUFICIENTES ARGUMENTOS PARA INICIAR EL PROGRAMA"<<endl;
        return 1;
    }
    tuple<vector<struct nodo*>, vector<elemento*>, int>lista=lector_dat((string)(argv[1]), true);

    
    vector<struct nodo*> nodos=get<0>(lista);
    vector<elemento*> elementos=get<1>(lista);
    int n_dims=get<2>(lista);
    
    if(!nodos.empty()&&!elementos.empty()){
        cout<<"GENERACIÓN DE NODOS Y ELEMENTOS, PROCEDIENDO AL CALCULO"<<endl;
    }
    else{
        cout<<"ERROR DETECTADO ";
        if(nodos.empty()){
            cout<<"EN LA CREACIÓN DE NODOS, SALIENDO DEL PROGRAMA"<<endl;
        }
        else if(nodos.empty()&&elementos.empty()){
            cout<<"EN LA CREACIÓN DE NODOS Y ELEMENTOS, SALIENDO DEL PROGRAMA"<<endl;
        }
        else{
            cout<<"EN LA CREACIÓN DE ELEMENTOS, SALIENDO DEL PROGRAMA"<<endl;
        }
        return 0;
    }

    int n_nodos=nodos.size();
    int n_elems=elementos.size();

    if(n_nodos<150){
        cout<<"NODOS:"<<endl;
        for(auto a:nodos){
            a->ver();
        }
        cout<<"----------------------------\nELEMENTOS:"<<endl;

        for(auto a:elementos){
            a->ver();
        }
        cout<<"----------------------------\n"<<endl;
    }
    
    //ENSAMBLE
    vector<vector<double> > mat_k_global(n_nodos*elementos[0]->n_grados_de_libertad, vector<double>(n_nodos*elementos[0]->n_grados_de_libertad, 0.0));
    vector<double> vect_f_global(n_nodos*elementos[0]->n_grados_de_libertad, 0.0);

    cout<<"CREANDO ENSAMBLE DE MATRIZ DE RIGIDEZ Y VECTOR DE FUERZA"<<endl;

    for(int i=0;i<n_elems;i++){
        if(n_nodos<150)cout<<"mat_k ";
        
        //obtenemos la matriz de rigidez
        vector<vector<double> > mat_k=elementos[i]->matriz_rigidez_elemental();

        
        if(n_nodos<150)cout<<" vect_f ";
        //obtenemos el vector de fuerza
        vector<double> vect_f=elementos[i]->vector_fuerza_elemental();
        if(n_nodos<150)cout<<" finalizados "<<i<<endl;
        
        //ensamblamos
        int n_dof=elementos[i]->n_grados_de_libertad;
        int total_dof=elementos[i]->n_nodos*n_dof;

        for(int j=0;j<total_dof;j++){
            //determinar a qué nodo local pertenece la fila
            int nodo_local_j=j/n_dof;
            //determinar qué grado de libertad específico
            int dof_j=j%n_dof;
            //calcular el índice en la matriz global
            int indice_global_j=(elementos[i]->nodos[nodo_local_j]->id*n_dof)+dof_j;
            
            for(int k=0;k<total_dof;k++){
                int nodo_local_k=k/n_dof;
                int dof_k=k%n_dof;
                int indice_global_k=(elementos[i]->nodos[nodo_local_k]->id*n_dof)+dof_k;

                mat_k_global[indice_global_j][indice_global_k]+=mat_k[j][k];
            }
            vect_f_global[indice_global_j]+=vect_f[j];
        }


        if(n_nodos>1000){
            if(i%int(floor(n_elems/10))==0) cout<<"AVANCE: "<<(n_elems/i)*100<<"%"<<endl;
        }
    }

    int n_dofs_nodo=elementos[0]->n_grados_de_libertad;

    int n_dofs=n_nodos*n_dofs_nodo;
    
    cout<<"ENSAMBLE CREADO EXITOSAMENTE, APLICANDO CONDICIONES"<<endl;
    
    //APLICACION DE CONDICIONES
    for(int i=0;i<n_nodos;i++){
        if(get<0>(nodos[i]->cond_dirichlet)){
            vector<double> valores=get<1>(nodos[i]->cond_dirichlet);

            for(int k=0;k<n_dofs_nodo;k++){
                int dof=nodos[i]->id*n_dofs_nodo+k;
                double valor=valores[k];

                //ajustar vector de fuerza
                for(int j=0;j<n_dofs; j++){
                    vect_f_global[j]-=mat_k_global[j][dof]*valor;
                }
                
                //anular fila y columna
                for(int j=0;j<n_dofs;j++){
                    mat_k_global[j][dof]=0.0;
                    mat_k_global[dof][j]=0.0;
                }

                //poner 1 en diagonal
                mat_k_global[dof][dof]=1.0;

                //imponer valor
                vect_f_global[dof]=valor;
            }
        }
    }
    
    cout<<"CONDICIONES APLICADAS EXITOSAMENTE, SOLUCIONANDO SISTEMA "<<endl;

    if(n_nodos<150){
        for(auto a:mat_k_global){
            for(auto b:a){
                cout<<b<<", ";
            }
            cout<<endl;
        }
        cout<<"----------------------"<<endl;
        for(auto a:vect_f_global){
            cout<<a<<", ";
        }
        cout<<"----------------------"<<endl;
    }
    
    //RESOLUCION
    vector<double> phi=factorizacion_choleski_llt(mat_k_global, vect_f_global);
    
    cout<<"SISTEMA SOLUCIONADO EXITOSAMENTE, ESCRIBIENDO RESPUESTA"<<endl;
    
    if(n_nodos<150){
        for(auto a:phi){
            cout<<a<<", ";
        }
        cout<<"----------------------"<<endl;
    }
    
    string titulo;
    string subtitulo;
    if(elementos[0]->problema=="Calor"){
        titulo="GiD Post Results File 1.0";
        subtitulo="Result \"Calor\" \"Heat\" 1 Scalar OnNodes";
    }
    else{
        titulo="GiD Post Results File 1.0\nResult \"Estres\" \"Desplazamientos\" 1 Vector OnNodes";
        subtitulo="ComponentNames \"Desplazamiento X\", \"Desplazamiento Y\", \"Desplazamiento Z\"";
    }
    
    escribir_respuesta<double>(phi, (string)(argv[2]), titulo, subtitulo, n_dofs_nodo);

    if(elementos[0]->problema=="Calor"){
        cout<<"CALCULANDO FLUJOS"<<endl;

        vector<vector<double> > flujos_global(n_nodos, vector<double>(n_dims, 0.0));
        for(int i=0;i<n_elems;i++){
            //obtenemos los flujos por nodo
            vector<vector<double> > flujos_por_nodo=elementos[i]->flujo_elemental(phi);

            //los sumamos al calculo global de los flujos
            for(int j=0;j<elementos[i]->n_nodos;j++){
                for(int k=0;k<elementos[i]->n_dims;k++){
                    flujos_global[elementos[i]->nodos[j]->id][k]+=flujos_por_nodo[j][k];
                }
            }
        }
        
        titulo="Result \"Nodal_Fluxes\" \"Flujo_nodo\" 1 Vector OnNodes";
        subtitulo="ComponentNames \"X-Flux\", \"Y-Flux\", \"Z-Flux\"";
        escribir_respuesta<double>(flujos_global, (string)(argv[2]), titulo, subtitulo);
        
        if(!nodos.empty()) for(int i=0;i<nodos.size();i++) delete nodos[i];
        if(!elementos.empty()) for(int i=0;i<elementos.size();i++) delete elementos[i];
        return 0;
    }
    
}
