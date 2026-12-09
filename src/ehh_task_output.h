/******************************************************************************/
// The kernel's outputs of one task kept in C++ memory rather than in R
// matrices (ehh_scan_cpp(external = TRUE)), and read by ehh_results_cpp().
// R specific (not part of the core shared with gensel): R does not count
// this memory when it decides to collect garbage, so that the outputs of
// large scans (e.g. 50 MB for an XP scan of 1.3M loci) set off no
// collection of their own.
/******************************************************************************/

#ifndef EHH_TASK_OUTPUT_H
#define EHH_TASK_OUTPUT_H

#include <cstddef>
#include <vector>

struct EhhTaskOutput {
  std::size_t n = 0;          // number of loci of the task
  int ncol = 0;               // number of value columns
  std::vector<double> values; // n x ncol, column-major (the kernel's out)
  std::vector<int> status;    // n x 2, column-major (the kernel's status)
};

#endif // EHH_TASK_OUTPUT_H
