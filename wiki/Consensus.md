# fqdup consensus

**The standalone `fqdup consensus` command is disabled in v2.3.0.** Although the name appears in the top-level help, the [dispatcher](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/main.cpp) exits with code 2. Choose the step that matches the evidence you want to combine.

## Two meanings of consensus

| Goal | Where it happens |
|---|---|
| Resolve a disagreement between mates of the same fragment | [Merge](Merge-algorithm.md#call-bases-in-a-merged-fragment) uses the overlap and base qualities. |
| Keep one read from a group of similar fragments | [Derep](Derep.md) selects an observed representative. [View](View.md) shows the recorded relationships. |

A family of ten reads can carry ten copies of a single early PCR error. If a variant matters to your analysis, keep the original reads and examine the support for that base. The family size alone cannot tell you how many independent molecules carried it.
