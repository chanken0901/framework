// Conservative sixth-order variable-coefficient operator. Same pair fluxes as
// add_variable_central6; no extra halo beyond the three-cell corner halo.
__device__ inline void variable_viscous_rhs(
    const double* v, double* rhs, const GridView& g, int i, int j, int k,
    double inverse_re, double heat, double idx, double idy, double idz) {
  constexpr double c1[3] = {0.75, -0.15, 1.0/60.0};
  constexpr double c2[3] = {1.5, -0.15, 1.0/90.0};
  const double inv[3] = {idx, idy, idz};
  const int center[3] = {i,j,k};
  const auto cell = cell_index(g,i,j,k);
  const double mu0 = inverse_re*viscosity_ratio(g,v[cell+3*g.cell_count]);
  double result[4]{};
  for(int d=0;d<3;++d) {
    const double base = energy_quadratic(v,g,i,j,k,d)+heat*v[cell+3*g.cell_count];
    for(int r=1;r<=3;++r) for(int sign=-1;sign<=1;sign+=2) {
      int p[3] = {center[0],center[1],center[2]}; p[d]+=sign*r;
      const auto pc=cell_index(g,p[0],p[1],p[2]);
      const double mup=inverse_re*viscosity_ratio(g,v[pc+3*g.cell_count]);
      double weight=.5*(mu0+mup)*c2[r-1]*inv[d]*inv[d];
      for(int a=0;a<3;++a)
        result[a]+=weight*(a==d?4.0/3.0:1.0)*(v[pc+a*g.cell_count]-v[cell+a*g.cell_count]);
      result[3]+=weight*(energy_quadratic(v,g,p[0],p[1],p[2],d)+heat*v[pc+3*g.cell_count]-base);
      weight=sign*c1[r-1]*inv[d]*mup;
      for(int a=0;a<3;++a) {
        if(a==d) continue;
        const double da=first_derivative(v+d*g.cell_count,g,p[0],p[1],p[2],a,inv[a]);
        const double db=first_derivative(v+a*g.cell_count,g,p[0],p[1],p[2],a,inv[a]);
        result[a]+=weight*da;
        result[d]-=weight*(2.0/3.0)*db;
        result[3]+=weight*(v[pc+a*g.cell_count]*da-(2.0/3.0)*v[pc+d*g.cell_count]*db);
      }
    }
  }
  for(int a=0;a<4;++a) rhs[cell+(a+1)*g.cell_count]+=result[a];
}
