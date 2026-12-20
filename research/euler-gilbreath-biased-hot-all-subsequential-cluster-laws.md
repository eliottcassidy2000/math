# Classification of all subsequential biased hot-run laws

Use the synthetic biased ternary model of [the two Lucas subsequences](https://github.com/eliottcassidy2000/math/blob/daf05ec907492f988d484cd4cd8a519e5bbfdf42/research/gilbreath-ternary-biased-hot-cluster-lucas-subsequences.md): parity even with probability p, and high bits H iid Bernoulli(r) on even cells. Assume 0<r<1 and r≠1/2. The following classifies all local output-process limits on an active even run, and hence all compound Poisson limits obtained at a fixed proposal intensity using the geometric run length. It does not model actual prime gaps.

Write D for forward XOR difference and put
```
b_j = (1−(1−2r)^(2^j))/2,    j≥1.
```
As depth tends to infinity, every convergent subsequence has one of the following laws:
- iid fair bits;
- D^s of an iid Bernoulli(b_j) sequence, for an integer s≥0 and a finite j≥1;
- a process with d independent fair initial bits and iid Bernoulli(b_j) d-th differences independent of them, for integers d≥1 and j≥1.

Every displayed process occurs: depth 2^k(2^j−1)+s for the second, and 2^k(2^j−1)−d for the third. A depth sequence having a growing block of ones with its lower end tending to infinity realizes the first. In the latter case choose the start of that block beyond the fixed window so no fixed positive displacement shrinks it.

## Why no other local limits occur

Pass to a further subsequence with the depths t converging 2-adically to z, and with popcount(t+a) tending to a finite integer or to infinity for each a≥0. This diagonal extraction preserves any original local weak limit. For a nonzero test mask S(x) of degree less than the window size, let a be its multiplicity at x=1. The exact Fourier coefficient is (1−2r)^wt((1+x)^t S), and the linked multiplicity bound is wt ≥ 2^popcount(t+a). If every shifted popcount diverges, every nontrivial coefficient vanishes.

Otherwise some a gives bounded popcount. Its 2-adic limit z+a has finitely many ones: any finite collection of its ones must stabilize in the approximating integers and consume that many slots of the bounded weight. Hence z is an ordinary signed integer. Choose widths k→∞ slowly enough that the low k bits of t agree with z, and write t=2^k A+z with A positive. For fixed a with z+a≥0, eventually popcount(t+a)=popcount(A)+popcount(z+a). For fixed a with z+a<0 the low k bits of t+a contain k−O(1) ones, so their weight diverges. The retained bounded clock thus implies that popcount(A) stabilizes at some j≥1.

When z≥0, (1+x)^t S is 2^j disjoint copies of (1+x)^z S, for each fixed S once k is large. This gives the second law. When z=−d<0, tests with a<d have vanishing coefficients. For a≥d the product consists of 2^j disjoint copies of S/(1+x)^d. These are the Fourier coefficients of the third law, by the invertible map from the output word to its first d bits and its d-th differences. Nothing about the positions of the j high ones matters after their separation from the finite test window.

## Transfer to clusters

Conditional on an active run, the number of eligible outputs L has law (1−p)p^(L−1), L≥1. Its geometric tail allows local-window convergence to be averaged over all L. The independent-run rare-event proof therefore gives exactly the compound Poisson laws obtained by counting ones in these L-output prefixes. Different local processes need not have different count laws; the classification is a list of all possible limits, not an assertion that the list is injective after counting.

This is an exact marked-address dictionary: a finite displaced depth has an ordinary difference or a fair boundary register depending on the sign of its 2-adic limit; only the number of remote ones controls the remaining bias.
