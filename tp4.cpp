#include "tp4.hpp"
//===========================================================================
// fonctions relatives à la classe SolveurEq

 SolveurEq::SolveurEq(fun f, int maxit=100, double e=1.e-06){
    maxiter=maxit;
    eps=e;
    f_=f;
    nbiter=0;
    stat=undef;
    xs=vector(1);
    fs=vector(1);
 }

 ostream& operator<<(ostream& out, const SolveurEq& s){
    out<<"methode de"<<s.methode()<<" : convergence en "<<s.nbiter<<"iterations, x= "<<s.xs[xs.size()-1]<<" f(x)= "<<s.fs[fs.size()-1];
 }


//===========================================================================
// fonctions relatives à la classe Dichotomie

Dichotomie::Dichotomie(fun f, double a, double b, int maxit=100, double e=1.e-06){

    maxiter=maxit;
    eps=e;
    f_=f;
    nbiter=0;
    stat=undef;
    xs=vector(1);
    fs=vector(1);
    a0=a;
    b0=b;
}

Dichotomie::solve(){
    int k=1;
    xs[0]=intermediaire();
    fs[0]=f(xs[0],id);
    while (k<=maxiter && abs(f(xs[xs.size()-1],id))>eps){
        if (f(a,id)*f(xs[xs.size()-1])<0){
            b=xs[xs.size()-1];
        }
        else{a=xs[xs.size()-1];}
        k+=1;
        xs.pushback((a+b)/2);
        fs.pushback(f(xs[xs.size()-1]),id);
    }
    return xs[xs.size()-1];
}

//===========================================================================
// fonctions relatives à la classe Newton

Newton(fun f, double x,int maxit=100, double e=1.e-06){
    maxiter=maxit;
    eps=e;
    f_=f;
    nbiter=0;
    stat=undef;
    xs=vector(1);
    fs=vector(1);
    ds=vector(1);
    x0=x;
    ds=vector(1);
}

Newton::solve(){
    int k=0;
    xs[0]=x0;
    fs[0]=f(xs[0],id);
    ds[0]=f(xs[0],dx);
    while (k<=maxiter && abs(f(xs[xs.size()-1],id))>eps){
        xs.pushback(xs[xs.size()-1]-fs[fs.size()-1]/ds[ds.size()-1]);
        fs.pushback(f(xs[xs.size()-1]),id);
        ds.pushback(f(xs[xs.size()-1]),dx);
    }
    return xs[xs.size()-1];
}

 //===========================================================================
// fonctions relatives à la classe regula-falsi

RegulaFalsi::RegulaFalsi(fun f, double a, double b, int maxit=100, double e=1.e-06){
    maxiter=maxit;
    eps=e;
    f_=f;
    nbiter=0;
    stat=undef;
    xs=vector(1);
    fs=vector(1);
    a0=a;
    b0=b;
}

RegulaFalsi::solve(){
    int k=1;
    xs[0]=intermediaire();
    fs[0]=f(xs[0],id);
    while (k<=maxiter && abs(f(xs[xs.size()-1],id))>eps){
        if (f(a,id)*f(xs[xs.size()-1])<0){
            b=xs[xs.size()-1];
        }
        else{a=xs[xs.size()-1];}
        k+=1;
        xs.pushback(b-(b-a)*f(b,id)/(f(b,id)-f(a,id)));
        fs.pushback(f(xs[xs.size()-1]),id);
    }
    return xs[xs.size()-1];
}

//===========================================================================
// fonctions relatives à la classe Secante

Secante::Secante(fun f, double x0, int maxit=100, double e=1.e-06){
    maxiter=maxit;
    eps=e;
    f_=f;
    nbiter=0;
    stat=undef;
    xs=vector(1);
    fs=vector(1);
    ds=vector(1);
    x0=x;
    ds=vector(1);
}

Secante::solve(){
    int k=0;
    xs[0]=x0;
    fs[0]=f(xs[0],id);
    ds[0]=f(xs[0],dx);
    while (k<=maxiter && abs(f(xs[xs.size()-1],id))>eps){
        xs.pushback(xs[xs.size()-1]-fs[fs.size()-1]/ds[ds.size()-1]);
        fs.pushback(f(xs[xs.size()-1]),id);
        ds.pushback();
    }
    return xs[xs.size()-1];
}

//===========================================================================
// appel externe des solveurs

