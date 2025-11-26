#ifndef TP4_HPP_INCLUDED
#define TP4_HPP_INCLUDED
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <iostream>
using namespace std;

enum Dif {id,dx};
enum Status{undef, cv, noncv};
enum Methode{dichotomie,regula_falsi, newton, secante};
typedef double (*fun)(double x, Dif d);  // alias de fonction double -> double

//===========================================================================
// classe parent des méthodes de résolution de f(x)=0 (Dichotomie, Newton, ..)
class SolveurEq
{
 protected:
  fun f_=nullptr;
 public:
  int maxiter=100;   // nombre maximum d'itérations
  double eps=1.e-06; // valeur du critère d'arrêt
  int nbiter=0;      // nombre d'iterations
  Status stat=undef; // status du solveur
  vector<double> xs; // liste des itérés xn
  vector<double> fs; // liste des f(xn)
  SolveurEq(fun f, int maxit=100, double e=1.e-06);    // constructeur
  virtual ~SolveurEq(){}                               // destructeur virtuel
  virtual string methode() const =0;                   // retourne le nom de la méthode utilisée
  virtual double solve() = 0;                          // résolution de f(x)=0
  virtual double intermediaire() const;
};
ostream& operator<<(ostream& out, const SolveurEq& s); // affichage des résultats
//===========================================================================
// classe Dichotomie, héritant de SolveurEq
class Dichotomie: public SolveurEq
{
 public:
     string methode()const{"dichotomie";}
  double a0,b0; // intervalle  de départ de la méthode de dichotomie f(a0)*f(b0)<0
  Dichotomie(fun f, double a, double b, int maxit=100, double e=1.e-06);
  double intermediaire(){(a0+b0)/2;}
  //...
};
//===========================================================================
// classe Newton, héritant de SolveurEq
class Newton: public SolveurEq
{
 public:
     string methode()const{"newton";}
  double x0; // point initial
    vector<double> ds;
  Newton(fun f, double x,int maxit=100, double e=1.e-06);
  //...
};
//===========================================================================
// classe RegulaFalsi, héritant de Dichotomie
class RegulaFalsi: public Dichotomie
{
 public:
    string methode()const{"regula_falsi";}
  RegulaFalsi(fun f, double a, double b, int maxit=100, double e=1.e-06);
  double intermediaire(){b0-(b0-a0)*f_(b0,id)/(f_(b0,id)-f_(a0,id));}
  //...
};
//===========================================================================
// classe Secante, héritant de Newton
class Secante: public Newton
{
 public:
    string methode()const{"secante";}
  Secante(fun f, double x0, int maxit=100, double e=1.e-06);
  double df(){((f_(xs[xs.size()-1]),id)-f_(xs[xs.size()-2],id))/(xs[xs.size()-1]-xs[xs.size()-2]);}
  //...
};
//===========================================================================
// appel externe des solveurs
double solve(fun f, Methode meth, double a, double b, int maxit=100, double eps=1e-06);

#endif // TP4_HPP_INCLUDED
