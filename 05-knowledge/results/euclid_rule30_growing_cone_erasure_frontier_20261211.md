# The growing Rule 30 cone is injective and has a one-sided erasure frontier

Distinguish the [fixed-wall strip](https://github.com/eliottcassidy2000/math/commit/19976a6764cf45855490a0ca3b27aa18dc9a2336) from the actual growing cone. Start with an arbitrary width-w row x_1,…,x_w, extend by zeros, and keep the full output y_0,…,y_(w+1). Then y_0=x_1 and y_(w+1)=x_w. Rule 30's left-permutive backward recurrence reconstructs the whole input from the interior and the right rim y_(w+1), so the growing map is injective. After t growing ticks its 2^w images occupy exactly 4^(−t) of the 2^(w+2t) framed rows: the count reduction is due to expanding ambient width, not loss of initial information.

**Exact left-only count.** Keep the interior and the left rim, but erase the right rim. With X_0=X_1=X_2=1 and X_n=X_(n−1)+2X_(n−3), the number of distinct outputs is
```
2^(w−1) + (X_w+X_(w−1))/2 + X_(w−2),  w≥2.
```
The first two terms are the interior-only image count. A double interior fiber splits under y_0 iff its two backward paths end with the same allowed x_0=0 but distinct x_1; in the earlier subset automaton this is the unmerged terminal pair AB. Its count is W_w=Y_(w−1)=X_(w−2). Merged paths already agree in x_1. Thus the left rim keeps a smaller exponentially rare ambiguity correction but, unlike the right rim, does not restore injectivity for w≥3.

**Complete erasure patterns for w≥3.** The full marked output permits exactly the following sets of erased coordinates without breaking injectivity: ∅, the three singletons {0},{1},{2}, and the pairs {0,1},{1,2}. Here coordinate indices increase left to right.

* y_2,…,y_(w+1) determine x_1,…,x_w from the right. This handles erasing {0,1} and its subsets.
* y_3,…,y_(w+1) determine x_2,…,x_w; y_0 gives x_1. This handles {1,2}.
* If x_2=1, changing x_1 changes exactly y_0 and y_2, so {0,2} cannot be erased.
* For any 3≤i≤w, choose both neighbors of x_(i−1) equal to 1 and change only x_(i−1). This changes only y_i, so no such coordinate can be erased even alone.
* The right rim cannot be erased alone. At w=3 the inputs (1,1,0),(1,0,1) have equal left rim and interior. At w≥4 start the interior output scan right to left with 0101. The two guesses for the last input bit merge to the same pair B=01; if any output labels remain, choose the last to make x_0=0. For w=4 no remaining label is needed. Both guesses therefore give distinct inputs with equal left rim and interior.

This identifies which entries of a **marked** cone must be retained as row reads; it does not supply an intrinsic labeling of an unspecified tournament. Direct enumeration checked all inputs for widths up to 16, testing every one-coordinate deletion and the exact left-only count; the multi-erasure classification follows from the explicit reconstructions and witnesses.
