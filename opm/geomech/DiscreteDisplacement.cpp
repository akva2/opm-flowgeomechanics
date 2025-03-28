#include <opm/geomech/DiscreteDisplacement.hpp>
namespace ddm{
double fractureK1(double dist,double width, double E, double nu){
    double K1;
    double mu = E/(2*(1+nu));//??
    K1 = (mu*sqrt(M_PI)/(2*std::sqrt(dist)*(1.0-nu)))*width;
    K1 /= 1.834; //factor found numerically //@@ Odd: changed this from '*' to '/'
    return K1;
}
/*
//formulas for share ned rotation to find share in correct directions
double fractureK2(double dist,double edist, double E, double nu){
    double K1;
    K1 = mu*sqrt(M_PI)/(2*sqrt(dist).*(1-nu))*emid;
    K1 *= 1.834; //factor found numerically
    return K1;
}

double fractureK3(double dist,double edist, double E, double nu){
    double K1;
    K1 = mu*sqrt(M_PI)/(2*sqrt(dist).*(1-nu))*edist*(1-nu);
    K1 *= 1.834; //factor found numerically
    return K1;
}
*/
double traceSymTensor(const Dune::FieldVector<double,6> symtensor){
  double trace = 0;
  for(int i=0; i < 3; ++i){
    trace += symtensor[i];
  }
  return trace;
}

Opm::SymmTensor<double>
strainToStress(const double E,const double nu, const Opm::SymmTensor<double>& strain){
    Opm::SymmTensor<double> stress;
    double volume_strain = strain.trace();
    double mu = E/(2*(1+nu));//??
    double lambda = 2 * mu * nu / (1 - 2 * nu);
    constexpr auto& ind = Opm::SymmTensor<double>::unique_indices;
    for(int i=0; i < 3; ++i){
        stress[ind[i]]   =  2*mu*strain[ind[i]] + (lambda * volume_strain);
        stress[ind[i+3]] += 2*mu*strain[ind[i+3]]; // [xy,xz,yz]
    }
    return stress;
}

Dune::FieldMatrix<double,3,3>
symTensor2Matrix(const Opm::SymmTensor<double>& symtensor) {
    Dune::FieldMatrix<double,3,3> mat;
    constexpr auto& ind = Opm::SymmTensor<double>::diag_indices;
    for (int i=0; i < 3; ++i){
        mat[i][i] = symtensor[ind[i]];
    }
    mat[2][1] = symtensor[Opm::VoigtIndex::YZ]; mat[1][2] = mat[2][1];
    mat[2][0] = symtensor[Opm::VoigtIndex::XZ]; mat[0][2] = mat[2][0];
    mat[1][0] = symtensor[Opm::VoigtIndex::XY]; mat[0][1] = mat[1][0];
    return mat;
}


double
tractionSymTensor(const Opm::SymmTensor<double>& symtensor,
                  const Dune::FieldVector<double,3>& normal) {
    assert(std::abs(normal.two_norm()-1) < 1e-13);
    double traction=0.0;
    constexpr auto& ind = Opm::SymmTensor<double>::unique_indices;
    for(int i=0; i < 3; ++i){
        traction += symtensor[ind[i]]*normal[i]*normal[i];
    }
    traction += 2*symtensor[Opm::VoigtIndex::YZ]*normal[0]*normal[1];// xy*nx*ny;
    traction += 2*symtensor[Opm::VoigtIndex::XZ]*normal[0]*normal[2];// xz*nx*nz
    traction += 2*symtensor[Opm::VoigtIndex::XY]*normal[1]*normal[2];// yz*ny*nz
    return traction;
}
void
//assembleMatrix(Dune::DynamicMatrix<Dune::FieldMatrix<double,1,1>>& matrix, const double E, const double nu, const Dune::FoamGrid<2, 3>& grid)
assembleMatrix(Dune::DynamicMatrix<double>& matrix, const double E, const double nu, const Dune::FoamGrid<2, 3>& grid)

{
    using Grid = Dune::FoamGrid<2, 3>;
    using GridView = typename Grid::LeafGridView;
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    ElementMapper mapper(grid.leafGridView(), Dune::mcmgElementLayout());
    for (auto elem1 : elements(grid.leafGridView())) {
        int idx1 = mapper.index(elem1);
        auto geom = elem1.geometry();
        auto center = geom.center();
        auto normal = normalOfElement(elem1);
        for (auto elem2 : elements(grid.leafGridView())) {
            int idx2 = mapper.index(elem2);
            // check if this is defined in relative coordinates
            Dune::FieldVector<double,3> slip;// = make3(1.0,0.0, 0.0);
            slip[0]=1;slip[1]=0;slip[2]=0;

            // symmetric stress voit notation
            auto strain = TDStrainFS(center, elem2, slip, nu);
            auto stress = strainToStress(E,nu,strain);

            double ntraction = stress.traction(normal);tractionSymTensor(stress,normal);
            // matrix relate to pure traction not area weighted
            matrix[idx1][idx2] = ntraction;
        }
    }
}
Opm::SymmTensor<double>
strain(const Dune::FieldVector<double, 3>& obs,
       const Dune::BlockVector<Dune::FieldVector<double, 3>>& slips,
       const Dune::FoamGrid<2, 3>& grid,
       const double /*E*/,
       const double nu)
{
    Opm::SymmTensor<double> strain;
    using Grid = Dune::FoamGrid<2, 3>;
    using GridView = typename Grid::LeafGridView;
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    ElementMapper mapper(grid.leafGridView(), Dune::mcmgElementLayout());
    for (auto elem1 : elements(grid.leafGridView())) {
        int idx1 = mapper.index(elem1);
        strain += TDStrainFS(obs, elem1, slips[idx1], nu);
    }
    return strain;
}

Dune::FieldVector<double, 3>
disp(const Dune::FieldVector<double, 3>& obs,
       const Dune::BlockVector<Dune::FieldVector<double, 3>>& slips,
       const Dune::FoamGrid<2, 3>& grid,
       const double /*E*/,
       const double nu)
{
    Dune::FieldVector<double, 3> disp;
    disp = 0.0;
    using Grid = Dune::FoamGrid<2, 3>;
    using GridView = typename Grid::LeafGridView;
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    ElementMapper mapper(grid.leafGridView(), Dune::mcmgElementLayout());
    for (auto elem1 : elements(grid.leafGridView())) {
        int idx1 = mapper.index(elem1);
        disp += TDDispFS(obs, elem1, slips[idx1], nu);
    }
    return disp;
}
}
