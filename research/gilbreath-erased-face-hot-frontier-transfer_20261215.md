# Exact multi-append integer cooling from an erased Pascal face

The [first-hot erasure-face enumerator](https://github.com/eliottcassidy2000/each-problem/blob/e6818b6e433b27a212c4cf1416307479322ca150/gilbreath/hot-first-append-erased-terminal-face-weight-enumerator.md) gives the complete endpoint histogram after one hot append from the weights of independent blocks. At the next append, total weight stops being sufficient. This note gives an exact transfer algorithm for **all prescribed appends**, without assuming that any intermediate row stays binary. Its memory is the number of erasure blocks that are simultaneously open in the chronological scan. This is the retirement principle in the [guarded-computation archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md), with a retained integer state rather than only parity.

## Stream the integer triangle by columns

Let the initial suffix have length L and the supplied incoming integers for d appends be c₁,…,c_d. Write x_i^(t) for its row at append t, with x_0^(t)=c_t and
```
x_(i+1)^(t) = |x_i^(t) − x_i^(t−1)|.
```
Start the state vector v=(c₁,…,c_d). On reading initial bit b_i, update all entries simultaneously:
```
v'_1 = |v_1−b_i|,     v'_t = |v_t−v_(t−1)| for t>1.
```
By induction this is exactly the next column, including when entries are hot. After L updates the first endpoint is v₁. The second endpoint is obtained by one additional update on entries t≥2, the third by the next update on entries t≥3, and so on. Entries omitted after an endpoint are never needed again except in the last column in which they were defined. This triangular flush therefore computes the entire endpoint tuple from the final state. Every retained integer is in [0,M], with M=max(1,c₁,…,c_d), since absolute differences preserve that interval.

## Count completions at the exact live width

Use the same erasure face A∪S, S⊆B, with disjoint address masks A and B and L a power of two. In the baseline suffix the free bit for S flips the whole block G_S={S∪U : U⊆A}; outside these blocks all original bits are determined. Scan positions in increasing order. When the first site of a block arrives, branch on its flip bit. Reuse that choice at its subsequent sites, and forget it immediately after its last site. At each column merge identical pairs (integer state, assignments on the still-open blocks), adding counts. This counts every original completion exactly once and uses no guessed independence among members of a block.

The live width **between reads** is exactly
```
w=0 if A=0;
w=2^(number of B bits below the most significant bit of A) otherwise.
```
Indeed the interval from first to last site is [S,S+A]. Let h be the highest set bit of A. Choices of S with different bits above h occur in disjoint bands: disjointness gives A plus the low part of B at most 2^(h+1)−1. Inside a band all starts occur in an interval of length <2^h, while every block has span A≥2^h. They are therefore all simultaneously open after the last start and before the first end. Thus the update takes O(L d (M+1)^d 2^w) state operations, plus O(d²) per surviving final state for the endpoint flush. Counts can be large and should use integer arithmetic. For example when every bit of A lies below every bit of B, w=1 even though there are 2^|B| independent flip variables. For A=0 singleton blocks branch and retire at the same read.

## Two appends already distinguish equal weights

Take L=8, erased ages {1,5}, hence A=1 and B=4 (numerical masks), and use the all-zero baseline. The two blocks are positions {0,1} and {4,5}. The completions 11000000 and 00001100 both have weight two. With supplied incoming word (2,5), their first integer endpoints are both zero, but the second endpoints are 2 and 0 respectively. Thus even the joint record of initial weight, first exact endpoint and second endpoint parity does not decide second cooling.

Checked the state-count histogram against 5,180 literal completions in 660 seeded instances (widths 4,8,16, up to five appends, carries from 0 through 8). All checks also matched the exact open-block width. The algorithm is conditional on a supplied baseline, erasure face and carry word. If only intervals of heights are available, they can be handled by a supplied initial allowed set of whole carry tuples; treating individually available values as independent need not model actual primes. No supply of these packets or binary bound for actual future prime carries is assumed.
