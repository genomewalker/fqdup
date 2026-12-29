# fqdup consensus

**The standalone `fqdup consensus` command is disabled in v2.3.0.** The top-level help lists the name, but the [dispatcher](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/main.cpp) returns exit code 2.

## Two meanings of consensus

| Goal | Where it happens |
|---|---|
| Resolve a disagreement between mates of the same fragment | [Merge](Merge-algorithm.md#call-bases-in-a-merged-fragment) uses the overlap and base qualities. |
| Keep one read from a group of similar fragments | [Derep](Derep.md) selects an observed representative. [View](View.md) shows the recorded relationships. |

A cluster of ten reads does not imply ten independent observations. A polymerase error early in amplification can appear in many descendants. Treat the representative as an observed sequence and retain the original data for variant analysis.
