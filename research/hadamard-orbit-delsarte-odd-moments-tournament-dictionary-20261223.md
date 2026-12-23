# Orbit-averaged Delsarte moments read tournament converse geometry

Circular pass 39, directory 000201. Source intro describes radial distance histograms and their Krawtchouk moments. The independent result below refines the moment by labelled graph orbit; it does not claim a coding-rate improvement.

For tournaments T,S on n labelled vertices, let M=binom(n,2), and h_w(T,S) be the probability that T differs from a uniform relabeling of S on w arcs. Define Krawtchouk polynomials K_j(w)=[z^j](1+z)^(M-w)(1-z)^w, and H_j(T,S)=∑_w h_w K_j(w).

Use the admissible-edge-graph dictionary from the previous converse-invariant note. For each graph orbit O of j edges whose stabilizer sign is trivial, set F_O(T) to the signed invariant monomial sum, normalized so every monomial in O occurs exactly once with coefficient ±1. Then
```
H_j(T,S)= sum_{admissible O, |edge|=j} F_O(T)F_O(S)/|O|.
```
Proof: K_j of a Hamming distance is the sum of all degree-j products x_E(T)x_E(S). Average x_E(S) over permutations; it vanishes for inadmissible E because a stabilizer reverses sign. Otherwise on the orbit its value is the signed normalized orbit sum divided by |O|. Sum over the orbit and multiply by the matching x_E(T). This proves the formula directly. In particular the matrices H_j on any named bank of tournaments are PSD Gram matrices. Their feature ranks on the full set of isomorphism classes are exactly the number of admissible j-edge shapes, since those shape polynomials are linearly independent on the labelled cube. The total odd feature rank is the number of paired-converse pairs.

## The explicit five-vertex Delsarte bridge
At n=5, M=10, all odd moments vanish except degrees 3 and 5. In the previous notation A is cubic star score and E is the normalized C4-with-leaf sum. There are 20 labelled stars and 60 labelled C4-leaf shapes, so
```
H_3(T,S)=A(T)A(S)/20,   H_5(T,S)=E(T)E(S)/60.
```
The entire difference h_w(T,S)−h_(10−w)(T,S) is reconstructed from these two scalars:
```
h_w-h_(M-w) = 2^(1-M) binom(M,w)
  * sum_(odd j) K_j(w) H_j / binom(M,j).
```
This is binary Fourier inversion of the radial histogram. Orthogonality ∑_w binom(M,w) K_i(w)K_j(w)=2^M binom(M,j)1[i=j] follows by multiplying two generating polynomials and summing over w, obtaining 2^M(1+uv)^M. Converse sends w to M-w, so exactly odd j survive. No Gaussian or asymptotic approximation is used.

Using lexicographic arc bits, the two positive-cubic representative tournaments masks 2 and 4 have respectively (A,E)=(8,24),(8,-8). Over 120 relabelings each, the signed count differences for w=0,...,4 are:
```
          2 v 2          2 v 4           4 v 4
        3,3,-9,-6,12   0,3,6,-6,-18    1,3,1,-6,-8
```
The reverse half is their negative and the middle difference is zero. All three pairs have identical cubic moment 16/5; their fifth moments are 48/5, -16/5, and 16/15 respectively. Thus the fifth direction is essential to distinguish the actual distance imbalance, not merely a different enumeration of the same cubic scalar. As a target-specific sufficient read, one fixed reference with E!=0 gives from H_5 alone the whole signed converse pair bucket, since E takes 0,±24,±8. This read is a complete distance moment (not a single physical arc).

Archive: balanced reflected traces odd-even distance (the true nearest error depends on shore shape), Chowla cube switching code (labelled orientation pins), nonlinear hot-offset transversal (read only uncertainty directions that change the desired target). The Delsarte source compresses distance into radial moments; here the orbit-aware signed features identify exactly the retained graph directions. Gauss's edge-sized partition Gram and Shannon's cycle rank are complementary fixed-target positivity laws. No code-rate or Chan–Pak existence theorem is asserted.
