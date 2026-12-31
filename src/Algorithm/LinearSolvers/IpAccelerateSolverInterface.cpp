// This code is published under the Eclipse Public License.
//
// Authors: Fabian Wein                      FAU    2026-12-31

#include "IpoptConfig.h"
#include "IpAccelerateSolverInterface.hpp"

#include <cmath>
#include <cstdlib>

namespace Ipopt
{

/** Accelerate reports an error by this callback and by the status, which we evaluate. The default callback aborts. */
static void IgnoreMessage(
   const char* /*message*/
)
{ }

AccelerateSolverInterface::AccelerateSolverInterface()
   : matrix_(),
     symbolic_(),
     numeric_(),
     have_symbolic_(false),
     have_numeric_(false),
     negevals_(-1),
     pivtol_changed_(false),
     pivtol_(0.),
     pivtolmax_(0.)
{ }

AccelerateSolverInterface::~AccelerateSolverInterface()
{
   ReleaseNumeric();
   ReleaseSymbolic();
}

void AccelerateSolverInterface::ReleaseSymbolic()
{
   if( have_symbolic_ )
   {
      SparseCleanup(symbolic_);
      have_symbolic_ = false;
   }
}

void AccelerateSolverInterface::ReleaseNumeric()
{
   if( have_numeric_ )
   {
      SparseCleanup(numeric_);
      have_numeric_ = false;
   }
}

void AccelerateSolverInterface::RegisterOptions(
   SmartPtr<RegisteredOptions> roptions
)
{
   roptions->AddBoundedNumberOption(
      "accelerate_pivtol",
      "Pivot tolerance for the linear solver Accelerate.",
      0., false,
      0.5, false,
      1e-8,
      "A smaller number pivots for sparsity, a larger number pivots for stability.");
   roptions->AddBoundedNumberOption(
      "accelerate_pivtolmax",
      "Maximum pivot tolerance for the linear solver Accelerate.",
      0., false,
      0.5, false,
      0.1,
      "Ipopt may increase accelerate_pivtol as high as accelerate_pivtolmax to get a more accurate solution to the linear system.");
}

bool AccelerateSolverInterface::InitializeImpl(
   const OptionsList& options,
   const std::string& prefix
)
{
   options.GetNumericValue("accelerate_pivtol", pivtol_, prefix);
   options.GetNumericValue("accelerate_pivtolmax", pivtolmax_, prefix);
   pivtolmax_ = Max(pivtol_, pivtolmax_);
   pivtol_changed_ = false;
   return true;
}

ESymSolverStatus AccelerateSolverInterface::InitializeStructure(
   Index        dim,
   Index        nonzeros,
   const Index* ia,
   const Index* ja
)
{
   ReleaseNumeric();
   ReleaseSymbolic();

   starts_.assign(ia, ia + dim + 1);
   rows_.assign(ja, ja + nonzeros);
   values_.assign(nonzeros, 0.);

   // the upper triangle in compressed rows is the lower triangle in compressed columns
   matrix_.structure.rowCount = dim;
   matrix_.structure.columnCount = dim;
   matrix_.structure.columnStarts = &starts_[0];
   matrix_.structure.rowIndices = &rows_[0];
   matrix_.structure.attributes.kind = SparseSymmetric;
   matrix_.structure.attributes.triangle = SparseLowerTriangle;
   matrix_.structure.blockSize = 1;
   matrix_.data = &values_[0];

   SparseSymbolicFactorOptions options = SparseSymbolicFactorOptions();
   options.orderMethod = SparseOrderMetis;
   options.malloc = std::malloc;
   options.free = std::free;
   options.reportError = IgnoreMessage;

   if( HaveIpData() )
   {
      IpData().TimingStats().LinearSystemSymbolicFactorization().Start();
   }
   // this is the only factorization that provides the inertia
   symbolic_ = SparseFactor(SparseFactorizationLDLTTPP, matrix_.structure, options);
   have_symbolic_ = true;
   if( HaveIpData() )
   {
      IpData().TimingStats().LinearSystemSymbolicFactorization().End();
   }

   if( symbolic_.status != SparseStatusOK )
   {
      Jnlst().Printf(J_ERROR, J_LINEAR_ALGEBRA, "Symbolic factorization with Accelerate failed with status %d.\n", (int) symbolic_.status);
      return SYMSOLVER_FATAL_ERROR;
   }
   return SYMSOLVER_SUCCESS;
}

ESymSolverStatus AccelerateSolverInterface::Factorization()
{
   ReleaseNumeric();

   SparseNumericFactorOptions options = SparseNumericFactorOptions();
   options.scalingMethod = SparseScalingEquilibriationInf;
   options.pivotTolerance = pivtol_;
   options.zeroTolerance = 1e-20;
   numeric_ = SparseFactor(symbolic_, matrix_, options);
   have_numeric_ = true;

   if( numeric_.status == SparseMatrixIsSingular )
   {
      return SYMSOLVER_SINGULAR;
   }

   int positive = 0;
   int zero = 0;
   int negative = 0;
   if( numeric_.status != SparseStatusOK || SparseGetInertia(numeric_, &positive, &zero, &negative) != 0 )
   {
      Jnlst().Printf(J_ERROR, J_LINEAR_ALGEBRA, "Factorization with Accelerate failed with status %d.\n", (int) numeric_.status);
      return SYMSOLVER_FATAL_ERROR;
   }
   Jnlst().Printf(J_DETAILED, J_LINEAR_ALGEBRA, "Accelerate: %d positive, %d zero and %d negative eigenvalues.\n", positive, zero, negative);

   negevals_ = negative;
   return zero > 0 ? SYMSOLVER_SINGULAR : SYMSOLVER_SUCCESS;
}

ESymSolverStatus AccelerateSolverInterface::MultiSolve(
   bool         new_matrix,
   const Index* /*ia*/,
   const Index* /*ja*/,
   Index        nrhs,
   Number*      rhs_vals,
   bool         check_NegEVals,
   Index        numberOfNegEVals
)
{
   if( new_matrix || pivtol_changed_ )
   {
      pivtol_changed_ = false;
      if( HaveIpData() )
      {
         IpData().TimingStats().LinearSystemFactorization().Start();
      }
      ESymSolverStatus status = Factorization();
      if( HaveIpData() )
      {
         IpData().TimingStats().LinearSystemFactorization().End();
      }
      if( status != SYMSOLVER_SUCCESS )
      {
         return status;
      }
   }

   if( check_NegEVals && negevals_ != numberOfNegEVals )
   {
      Jnlst().Printf(J_DETAILED, J_LINEAR_ALGEBRA, "In AccelerateSolverInterface::MultiSolve: negevals_ = %" IPOPT_INDEX_FORMAT ", but numberOfNegEVals = %" IPOPT_INDEX_FORMAT "\n", negevals_, numberOfNegEVals);
      return SYMSOLVER_WRONG_INERTIA;
   }

   DenseMatrix_Double rhs = DenseMatrix_Double();
   rhs.rowCount = matrix_.structure.rowCount;
   rhs.columnCount = nrhs;
   rhs.columnStride = rhs.rowCount;
   rhs.data = rhs_vals;

   if( HaveIpData() )
   {
      IpData().TimingStats().LinearSystemBackSolve().Start();
   }
   SparseSolve(numeric_, rhs);
   if( HaveIpData() )
   {
      IpData().TimingStats().LinearSystemBackSolve().End();
   }
   return SYMSOLVER_SUCCESS;
}

bool AccelerateSolverInterface::IncreaseQuality()
{
   if( pivtol_ >= pivtolmax_ )
   {
      return false;
   }
   pivtol_changed_ = true;

   Jnlst().Printf(J_DETAILED, J_LINEAR_ALGEBRA, "Increasing pivot tolerance for Accelerate from %7.2e ", pivtol_);
   pivtol_ = Min(pivtolmax_, std::pow(pivtol_, Number(0.75)));
   Jnlst().Printf(J_DETAILED, J_LINEAR_ALGEBRA, "to %7.2e.\n", pivtol_);
   return true;
}

} // namespace Ipopt
