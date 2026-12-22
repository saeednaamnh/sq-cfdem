// Momentum exchange of the drag with the fluid cells (sqGeom::addExchange).
#include <cstdio>
#include <random>
#include <cmath>
#include "spheroidGeometry.H"
struct V3 { double x, y, z; };
V3 operator+(V3 a, V3 b){ return {a.x+b.x, a.y+b.y, a.z+b.z}; }
V3 operator-(V3 a, V3 b){ return {a.x-b.x, a.y-b.y, a.z-b.z}; }
V3 operator*(double s, V3 a){ return {s*a.x, s*a.y, s*a.z}; }
V3& operator+=(V3& a, V3 b){ a = a+b; return a; }
double mag(V3 a){ return std::sqrt(a.x*a.x+a.y*a.y+a.z*a.z); }
int main(){
  int fails = 0;
  std::mt19937 g(11); std::uniform_real_distribution<double> R(-1,1), P(0,1);
  // 1. random particles in one cell: source at the current cell velocity = - total drag
  double worst = 0, worstOld = 0;
  for (int t = 0; t < 2000; t++){
    const double V = 0.5 + P(g); const V3 U = {R(g),R(g),R(g)};
    double K = 0; V3 S = {0,0,0}, F = {0,0,0}, m = {0,0,0}; double w1 = 0;
    for (int i = 0; i < 40; i++){
      const double beta = P(g), w = P(g);
      const V3 up = {R(g),R(g),R(g)}, uf = U + 0.5*V3{R(g),R(g),R(g)};
      Foam::sqGeom::addExchange(beta, up, uf, U, w, V, K, S);
      F += (w*beta)*(uf - up); m += w*up; w1 += w;
    }
    const V3 got = V*(S - K*U); worst = std::max(worst, mag(got + F)/mag(F));
    const V3 Us = (1/w1)*m; const double Kold = mag(F)/mag(U - Us)/V;      // implicitCouple of CFDEMcoupling
    worstOld = std::max(worstOld, mag((V*Kold)*(Us - U) + F)/mag(F));
  }
  printf("  reaction = -drag: worst relative error %.1e (|F|/|U-Us| form: %.2f)\n", worst, worstOld);
  if (worst > 1e-12) { fails++; printf("  FAIL\n"); }
  // 2. grains moving exactly with a linear shear flow feel no drag and leave the fluid alone
  double K = 0; V3 S = {0,0,0}; const V3 U = {0.3,0,0}; const double gd = 0.7;
  for (int i = 0; i < 50; i++){ const double dz = 2*R(g); const V3 u = {0.3 + gd*dz, 0, 0};
    Foam::sqGeom::addExchange(P(g), u, u, U, 1.0, 1.0, K, S); }
  const double e = mag(S - K*U)/(K*mag(U));
  printf("  grains following the shear: net force %.1e\n", e); if (e > 1e-12) { fails++; printf("  FAIL\n"); }
  printf("%d failures\n", fails); return fails != 0; }
