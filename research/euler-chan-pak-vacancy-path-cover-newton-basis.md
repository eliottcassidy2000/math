# The vacancy count has a directed path-cover basis

The [one-vacancy phase formula](https://github.com/eliottcassidy2000/math/blob/d01fd037ef29624ac6fcbd5f2bb588f08439f51a/research/shannon-chan-pak-one-vacancy-cyclic-phase-safety-polynomial.md) admits a second, positive basis in which the variables are actual vacancies, not cyclic descents. For a tournament T on n vertices, let C_j count partitions of its vertices into j unordered nonempty directed paths, counting each path with its ordered vertex sequence and allowing singleton paths. Then for every k≥1,

    F_T(n+k) = Σ_(j=1)^n C_j (k−1)_(j−1),

where (x)_r denotes the falling factorial (and is zero for integer 0≤x<r). In particular F_T(n+k) ≡ HP(T) mod (k−1) for k≥2. The full polynomial recovers every C_j by forward differences with no odd/even ambiguity:
    
    C_j = Δ^(j−1) F_T(n+1) / (j−1)!.

## Direct construction

Walk backward through the cyclic phases. Each maximal occupied run gives a directed path, because at each unit gap the tournament's forward arc must oppose the order of increasing phases. The j runs are separated by j positive vacancy gaps containing k vacant positions in total. Conversely an unordered path cover, a cyclic order of its j distinct paths, and a positive gap composition after them determine the phase assignment up to rotation. Fix a canonical first path (for example the one containing the distinguished vertex); there are (j−1)! cyclic orders and binom(k−1,j−1) gap compositions. Rotate the resulting layout so the distinguished vertex is at phase zero. No further choices remain, even for paths with equal lengths, because the paths contain disjoint labeled vertices. This proves the formula.

For example the second-vacancy count is HP(T)+C_2, and the third is HP(T)+2C_2+2C_3. For a transitive tournament each vertex set has a unique directed spanning path, so C_j is the Stirling number of the second kind, and the identity gives F_T(n+k)=k^(n−1).

This is the unsigned path-partition side of the [Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569): the coefficient of a monomial in j named variables, of positive exponents summing to n, counts ordered blocks of those prescribed sizes whose internal adjacencies run in a fixed tournament direction (reverse each block if using the opposite convention). Summing over all size compositions gives j! C_j. Thus the cyclic vacancy polynomial keeps an explicit aggregate of the path-partition data, not merely the Hamilton path count.

## Change of basis and the even-order ambiguity

Compare the Newton coefficients of the cyclic-descent formula in the variable k−1. Ordinary forward differences of the generalized binomial polynomial give

    (j−1)! C_j = Σ_(r=0)^n a_r binom(n−r,n−j).

This uses no arithmetic hypotheses and shows why the even-order descent ambiguity cancels from *every* vacancy coefficient, not just from HP. It also proves that evaluating the vacancy polynomial at integer q shows a divisibility constraint: the (j−1)-st forward difference at q=n+1 is a nonnegative multiple of (j−1)!.

These statements are exact tournament identities for any cyclic modulus; they do not settle eventual odd-value coverage.
