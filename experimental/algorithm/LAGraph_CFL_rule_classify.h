//----------------------------------------------------------------------------
// LAGraph_CFL_rule_classify.h: shared rule-classification macro for CFL-r
//----------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

#ifndef LAGRAPH_CFL_RULE_CLASSIFY_H
#define LAGRAPH_CFL_RULE_CLASSIFY_H

#include "LG_internal.h"   // for GrB_Index

// Groups rules[0..n) by RHS shape into caller-provided index arrays:
//   - epsilon  (prod_A == -1, which implies prod_B == -1)
//   - terminal (prod_A != -1 && prod_B == -1)
//   - binary   (prod_A != -1 && prod_B != -1)
//
// Works for both LAGraph_rule_WCNF and LAGraph_rule_EWCNF, since both expose
// prod_A/prod_B with the same meaning. The rules are assumed to be validated
// (the invariant prod_A == -1 => prod_B == -1 is guaranteed by prior
// validation, e.g. LAGraph_CFL_check_grammar_input or the adv-family rule
// check). On return, the three count arguments hold the number of rules of
// each type, and their sum equals n.
//
// The count arguments must be lvalues (e.g. *eps_count or eps_rules_count);
// the array arguments must be allocated with at least n elements each.
#define CFL_CLASSIFY_RULES(rules, n, eps_arr, eps_cnt, term_arr, term_cnt, bin_arr, bin_cnt) \
    do {                                                                                     \
        for (GrB_Index i = 0; i < (n); i++) {                                                \
            if ((rules)[i].prod_A == -1)      (eps_arr)[(eps_cnt)++]  = i;                   \
            else if ((rules)[i].prod_B == -1) (term_arr)[(term_cnt)++] = i;                  \
            else                              (bin_arr)[(bin_cnt)++]  = i;                   \
        }                                                                                    \
    } while (0)

#endif
