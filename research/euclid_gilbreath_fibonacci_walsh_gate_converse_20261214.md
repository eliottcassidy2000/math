# A Fibonacci-sized Walsh witness for stopped randomized forecasts

Input: [Hadamard's rank converse for one Walsh shell](https://github.com/eliottcassidy2000/math/commit/a0d42c7577b4519858e6a7a34177309bacfd7174) and [the arbitrary-history BSC cut](https://github.com/eliottcassidy2000/math/commit/1ab99d0cf03485bb18eaee25c9085c419e9a335f). The change is to use an observable gate of a *different length for each Walsh character*, without conditioning or renormalizing any row of the resulting matrix. All columns therefore test the same forecast bank.

**Result.** In the fair-parity cap-two iid model let ρ=|1−2q|∈(0,1), b=−log₂ρ. The worst known cut demands Ω_q(ε^(−w)) randomized forecast states for uniform full-future TV error ε, where w is the unique positive solution of
```
2^(−w) + 2^(−(1+b)w) = 1.
```
At q=1/4, w=log₂((1+√5)/2)=0.6942419136… . The bound has no inverse-logarithmic prefactor. It improves the single-shell value above 0.6868; it does not match the currently available [upper exponent 0.874905](https://github.com/eliottcassidy2000/math/commit/a863c316b6a7f3dc50751044eb6c10f994807a87). No claim concerns prime gaps or an online register.

## Use a bank of gates instead of one gate for the whole shell

Take a dyadic old width N at least B=floor(log₂(1/(4ε))) and let x run over the 2^N attainable all-even decoded histories. On the event E_j of no 1 among the first j future reads, j≤N, inverse Pascal yields the first j coordinates of x XOR Z, with Z fresh divided bits iid Bernoulli(q). The event has probability 2^(−j).

For a nonempty subset S of the one-indexed old coordinates, let j=max S and let the future test be zero outside E_j and equal to its decoded output Walsh sign on S inside E_j. Its absolute value is ≤1, and its expectation is exactly
```
a_S χ_S(x),    a_S=2^(−max S)(1−2q)^|S|.
```
Include the empty-set constant test, with a_empty=1. The selected index family consists of S with max S+b|S|≤B, so every coefficient has magnitude at least 4ε. An ε-TV approximate future law errs on each test by at most 2ε. Divide each column by a_S. The exact columns are distinct orthonormal Walsh characters under the uniform probability measure on histories. Each approximate column differs from the exact one in this L² norm by at most 1/2.

Most importantly, the entire approximate matrix has rank at most D, the number of shared forecast laws: for every S the column is the fixed expectation in each bank state, multiplied by the *same* row of mixing weights. No conditioning is performed on the approximate laws. If there are m selected characters, the squared Frobenius error with normalized rows is at most m/4 and at least m−D (apply the difference to an orthonormal basis of the approximate matrix's kernel). Thus D≥3m/4, with no shell-size loss.

## The Fibonacci count and the general weighted count

At q=1/4, b=1. For each cardinality k, the largest element must be ≤B−k, giving exactly binom(B−k,k) subsets. The number m is F_(B+1), with F_1=F_2=1: equivalently it counts placements of k nonoverlapping dominoes among B cells, the other cells occupied by monomers. This is a new use of the familiar [Fibonacci/Zeckendorf prefix perspective](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/00-navigation/S124.md) at the observable support level, not a relation between the underlying dynamics. Asymptotics give m≈φ^(B+1)/√5 and m=Θ(ε^−log₂φ).

For general b, represent a nonempty S by a binary word ending in 1 of length max S. Give a zero cost 1 and a one cost 1+b. Its cost is exactly max S+b|S|. In the Bernoulli prefix measure with probabilities 2^(−w) and 2^(−(1+b)w), the cylinder of a word of cost t has mass 2^(−wt). The first prefixes to exceed B−(1+b) form a full prefix partition, each with mass ≤2^(−w(B−(1+b))). They therefore number at least 2^(w(B−(1+b))). Their immediate parents have cost ≤B−(1+b), and each parent has at most two children. Appending a 1 to every distinct parent gives distinct selected words of cost ≤B. This proves m=Ω_q(2^(wB)). Conversely each unit half-open cost interval contains at most one prefix per random infinite path (each step costs at least one), so words with costs in [B−l−1,B−l) number at most 2^(w(B−l)). Summing the geometric series (and including possible words at B) gives the matching O_q(2^(wB)) for this witness family. The matching count is not a claim of a matching stochastic upper bound.
