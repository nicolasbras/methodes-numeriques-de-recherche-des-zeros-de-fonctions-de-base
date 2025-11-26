#include <iostream>
#include "tp4.hpp"
using namespace std;

Dif d=id;

double f(double x, Dif d=id)  // (x+3)(x-1)^2
{
  if(d==dx) return (x-1)*(3*x+5);
  return (x+3)*(x-1)*(x-1);
}

int main()
{
  cout<<"Resolution de (x+3)(x-1)^2=0 (-3 et 1)"<<endl;
  double a=-4., b=4./3, eps=1E-9;
  int maxit=100;
  Dichotomie dic(f,a,b,maxit,eps);
  dic.solve(); cout<<dic<<endl;
  RegulaFalsi reg(f,a,b,maxit,eps);
  reg.solve(); cout<<reg<<endl;
  double x0=-4./3;
  Newton newt(f,x0,maxit,eps);
  newt.solve(); cout<<newt<<endl;
  Secante sec(f,x0,maxit,eps);
  sec.solve(); cout<<sec<<endl;
  //test polymorphisme
  cout<<"test polymorphisme"<<endl;
  SolveurEq* seq= new Secante(f,x0,maxit,eps);
  seq->solve(); cout<<(*seq)<<endl;;
  delete seq;
  //test appel externe
  cout<<"utilisation de l'appel externe"<<endl;
  solve(f,dichotomie,-4,4./3,100,1e-09);
  solve(f,regula_falsi,-4,4./3,100,1e-09);
  solve(f,newton,-4./3,0.,100,1e-09);
  solve(f,secante,-4./3,0.,100,1e-09);
  return 0;
}
