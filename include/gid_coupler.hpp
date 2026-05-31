#ifndef GID_HPP
#define GID_HPP

#include "../include/utils.hpp"
#include "../include/funciones_calor.hpp"
#include <iostream>
#include <iterator>
#include <random>
#include <vector>
#include <unordered_map>
#include <typeinfo>
#include <tuple>
#include <fstream>

using namespace std;

tuple<vector<struct nodo*>, vector<elemento*>, int> lector_dat(const string& dat_file, bool verbose=false);

void escribir_respuesta_estatica(vector<double> phi, string nombre);

template <typename T> void escribir_respuesta(vector<T> phi, string nombre, string titulo, string subtitulo){
    string nombre_1=nombre+".post.res";
    ifstream infile_1(nombre_1.c_str());
    ofstream file;

    if(infile_1.good()){
        file.open(nombre_1.c_str(), ios::app);
    } 
    else{
        file.open(nombre_1.c_str());
    }

    if(!file.is_open()){
        cout<<"No se pudo abrir el archivo "<<nombre_1<<endl;
        return;
    }

    file<<titulo<<endl;
    file<<subtitulo<<endl;
    file<<"Values"<<endl;

    for(int i=0;i<phi.size();i++){
        file<<"      "<<i+1<<"     "<<scientific<<phi[i]<<endl;
    }
    file<<"End Values"<<endl;

    string nombre_2=nombre+".results";
    ifstream infile_2(nombre_2.c_str());
    ofstream file_2;

    if(infile_2.good()){
        file_2.open(nombre_2.c_str(), ios::app);
    } 
    else{
        file_2.open(nombre_2.c_str());
    }

    if(!file_2.is_open()){
        cout<<"No se pudo abrir el archivo "<<nombre_1<<endl;
        return;
    }

    file_2<<titulo<<endl;
    file_2<<subtitulo<<endl;
    file_2<<"Values"<<endl;

    for(int i=0;i<phi.size();i++){
        file_2<<"      "<<i+1<<"     "<<scientific<<phi[i]<<endl;
    }
    file_2<<"End Values"<<endl;
}

template <typename T> void escribir_respuesta(vector<vector<T> > phi, string nombre, string titulo, string subtitulo){
    string nombre_1=nombre+".post.res";
    ifstream infile_1(nombre_1);
    ofstream file;

    if(infile_1.good()){
        file.open(nombre_1.c_str(), ios::app);
    } 
    else{
        file.open(nombre_1.c_str());
    }

    if(!file.is_open()){
        cout<<"No se pudo abrir el archivo "<<nombre_1<<endl;
        return;
    }

    if(!titulo.empty()) file<<titulo<<endl;
    if(!subtitulo.empty())file<<subtitulo<<endl;
    file<<"Values"<<endl;

    for(int i=0;i<phi.size();i++){
        file<<"      "<<i+1<<"     ";
        for(int j=0;j<phi[i].size();j++){
            file<<scientific<<phi[i][j]<<"     "<<endl;
        }
    }
    file<<"End Values"<<endl;

    string nombre_2=nombre+".results";
    ifstream infile_2(nombre_2);
    ofstream file_2;

    if(infile_2.good()){
        file_2.open(nombre_2.c_str(), ios::app);
    } 
    else{
        file_2.open(nombre_2.c_str());
    }

    if(!file_2.is_open()){
        cout<<"No se pudo abrir el archivo "<<nombre_1<<endl;
        return;
    }

    if(!titulo.empty()) file_2<<titulo<<endl;
    if(!subtitulo.empty()) file_2<<subtitulo<<endl;
    file_2<<"Values"<<endl;

    for(int i=0;i<phi.size();i++){
        file_2<<"      "<<i+1<<"     ";
        for(int j=0;j<phi[i].size();j++){
            file_2<<scientific<<phi[i][j]<<"     ";
        }
        file_2<<endl;
    }

    file_2<<"End Values"<<endl;
}

#endif