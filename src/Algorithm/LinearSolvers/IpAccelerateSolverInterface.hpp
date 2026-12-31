// This code is published under the Eclipse Public License.
//
// Authors: Fabian Wein                      FAU    2026-12-31

#ifndef __IPACCELERATESOLVERINTERFACE_HPP__
#define __IPACCELERATESOLVERINTERFACE_HPP__

#include "IpSparseSymLinearSolverInterface.hpp"

#include <Accelerate/Accelerate.h>

#include <vector>

namespace Ipopt
{

/** Interface to the sparse LDL^T factorization of the Accelerate framework from Apple.
 *
 * Requires macOS 13, the first version that provides the inertia.
 * @since 3.14.21
 */
class AccelerateSolverInterface: public SparseSymLinearSolverInterface
{
public:
   /** @name Constructor/Destructor */
   ///@{
   AccelerateSolverInterface();

   virtual ~AccelerateSolverInterface();
   ///@}

   bool InitializeImpl(
      const OptionsList& options,
      const std::string& prefix
   );

   /** @name Methods for requesting solution of the linear system. */
   ///@{
   virtual ESymSolverStatus InitializeStructure(
      Index        dim,
      Index        nonzeros,
      const Index* ia,
      const Index* ja
   );

   virtual Number* GetValuesArrayPtr()
   {
      return &values_[0];
   }

   virtual ESymSolverStatus MultiSolve(
      bool         new_matrix,
      const Index* ia,
      const Index* ja,
      Index        nrhs,
      Number*      rhs_vals,
      bool         check_NegEVals,
      Index        numberOfNegEVals
   );

   virtual Index NumberOfNegEVals() const
   {
      return negevals_;
   }
   ///@}

   /** @name Options of Linear solver */
   ///@{
   virtual bool IncreaseQuality();

   virtual bool ProvidesInertia() const
   {
      return true;
   }

   virtual EMatrixFormat MatrixFormat() const
   {
      return CSR_Format_0_Offset;
   }
   ///@}

   static void RegisterOptions(
      SmartPtr<RegisteredOptions> roptions
   );

private:
   /** @name Default Compiler Generated Methods (Hidden to avoid implicit creation/calling). */
   ///@{
   AccelerateSolverInterface(
      const AccelerateSolverInterface&
   );

   void operator=(
      const AccelerateSolverInterface&
   );
   ///@}

   /** factorizes the matrix and determines the number of negative eigenvalues */
   ESymSolverStatus Factorization();

   void ReleaseSymbolic();

   void ReleaseNumeric();

   /** @name Matrix, matrix_ points to the vectors */
   ///@{
   std::vector<long> starts_;
   std::vector<int> rows_;
   std::vector<Number> values_;
   SparseMatrix_Double matrix_;
   ///@}

   /** @name Factors */
   ///@{
   SparseOpaqueSymbolicFactorization symbolic_;
   SparseOpaqueFactorization_Double numeric_;
   bool have_symbolic_;
   bool have_numeric_;
   ///@}

   /** number of negative eigenvalues of the last factorization */
   Index negevals_;

   /** whether the pivot tolerance has changed since the last factorization */
   bool pivtol_changed_;

   /** @name Solver specific options */
   ///@{
   Number pivtol_;
   Number pivtolmax_;
   ///@}
};

} // namespace Ipopt

#endif
