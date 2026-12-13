# Every tall equal-length interval band has a four-state decoder

Extend the [four-start cone and raw Hall seam](https://github.com/eliottcassidy2000/math/commit/62bfb263c76a373086b1fa0ecbbd2dc786649712). This is uniform over the number and spacing of starts. Let the equal-length intervals have length a and starts s_0<⋯<s_k, with a≥s_k−s_0 (tall band; the common core may be empty). The output is the XOR of their ANDs.

Shift coordinates to s_0=0. Factor out the AND J of the common core [s_k,a). For 1≤j≤k put L_j equal to the AND of the left wing [s_(j−1),s_j) and R_j the AND of the right wing [a+s_(j−1),a+s_j). The two wings are disjoint since a≥s_k, and all gap blocks are nonempty. The remaining output is
```
G = XOR over i=0..k of (product of L_j for j>i)(product of R_j for j≤i).
```

**Upper bound, including raw variables inside each gap.** Maintain two Boolean registers (f,p), initially (1,1). In order j=1,2,…,k, read the bits of R_j (AND them into p), then the bits of L_j (AND them into f), then replace f by f XOR p. After step j, p is the prefix product of the R's and f is the displayed polynomial truncated to j. The invariant is the recurrence f_j=L_j f_(j−1) XOR p_j. Read the core last, AND-ing it into f. Thus four continuation states always suffice; no individual long run length or active-start list is retained. For a tall Lucas band the k+1 is a power of two, but the proof does not need that restriction.

**Sharpness for at least four starts.** Restrict J to 1, and if k≥4 set R_4=0 and all L_j for j≥4 to 1. This deletes the terms i≥4 and leaves precisely the four-start polynomial. Within each of its six gap blocks fix all but one bit to 1. The four-start residual lower bound then applies to any order induced on those six remaining bits: every three-variable prefix gives at least four distinct residuals, as proved in the [exact base case](https://github.com/eliottcassidy2000/math/commit/62bfb263c76a373086b1fa0ecbbd2dc786649712). A restriction cannot increase the required width for the order induced from the original decoder. Thus four states are necessary.

**Remaining tall Lucas cases.** One start gives an AND, width two (assuming a nonempty interval). Two starts with one-bit gap blocks give two wing bits XOR-ed then AND-ed with the core, width two. If both gap blocks have length at least two, restrict to XOR of two disjoint two-bit ANDs. If the first two bits hit distinct blocks their four residuals are already distinct; if they finish one block, reading the first bit of the other again yields four residuals. Thus width four is sharp. This classifies the optimal fixed raw read width on all tall unrestricted Lucas bands. It does not show that an actual prime cone is tall or supplies a cold core mark.
