# Complete panel families at the two optimal corners

The [unconditional lower bound](https://github.com/eliottcassidy2000/math/blob/4f36ae3b86daa48c3cebc320af53a65822e64c16/research/shannon-gilbreath-row110-unconditional-nine-ten-prime-optima.md) enumerates exactly two candidate nine-test panels at cutoff1409 and four ten-test panels at cutoff1223. All six pass the [exact common-function decision diagram](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) on the full 262,144-gap coarse tape. Thus the candidate upper counts are exact: **two** optimal nine-test panels at their sharp ceiling, and **four** optimal ten-test panels at the least possible ceiling.

|Prime panel|Ambiguous raw blocks|Nonconstant at row90|Nonconstant at row110|Maximum row112|
|---|---:|---:|---:|---:|
|3, 5, 13, 43, 47, 67, 761, 1223, 1409|26110|72|0|1|
|3, 5, 7, 13, 17, 47, 67, 71, 761, 1223|20306|67|0|1|
|3, 5, 13, 43, 47, 67, 1223, 1237, 1409|26112|85|0|1|
|3, 5, 13, 17, 43, 47, 67, 71, 761, 1223|23984|76|0|1|
|3, 5, 13, 43, 47, 67, 71, 101, 761, 1223|25430|77|0|1|
|3, 5, 13, 43, 47, 67, 71, 761, 1171, 1223|25703|76|0|1|

All leading wall tests pass, and no actual magnitude or checkpoint position is supplied. The first two conditions are nonconstant count zero and height2 at row110, and height1 at row112. To replay use the exact addWheel(Q) function in the linked sufficiency paper for each displayed panel. The independent [Littlewood nine-panel classification](https://github.com/eliottcassidy2000/math/blob/e48b77a84b17ac99293d5275cacaa3aea91847d5/research/littlewood-gilbreath-row110-exactly-two-optimal-nine-prime-panels.md) agrees.

The exact sets are a finite seed certificate, not a classification of panels with larger cutoff or of infinite prime-wall renewal.