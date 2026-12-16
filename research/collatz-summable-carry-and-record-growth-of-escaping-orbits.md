# Summable Collatz carry on every nonrepeating orbit

The [overlapping-window entropy calculation](https://github.com/eliottcassidy2000/math/blob/3075dcb8f45249edf96928f06783e4ec6b31043b/research/collatz-coefficient-survivor-window-entropy-superlinear-growth.md) converts residue information into real height. The [uniform thin-orbit bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) does more: it makes the **entire multiplicative carry summable**, rather than costing a factor of T in the height estimate. In particular the leading coefficient for record log-multiplier rises from 1/H−1 to **1/H=1.052680858608…**. No inference of convergence is made.

## Finite carry distortion, uniformly and without a no-crossing assumption

Write x_i=T^i(n) for the shortcut orbit, B_i for its odd count, p_i=3^(B_i)/2^i, and A_i=x_i/p_i. The one-step relation is exact:

    A_(i+1)/A_i = 1                 if x_i is even,
                  1+1/(3 x_i)      if x_i is odd.

For any nonrepeating positive orbit segment the number of its vertices below X is O(X^σ) uniformly for some σ<1 (a short independent proof is below). Consequently dyadic summation gives an absolute C such that for every Y≥1,

    Σ_(i: x_i≥Y) 1/x_i ≤ C Y^(σ−1).

Taking logarithms in the one-step relation shows that 1≤A_j/A_i≤C₀ for any consecutive portion of such a segment, with C₀ absolute. On a portion entirely above Y the sharper upper bound is exp(O(Y^(σ−1))). The theorem applies even when p_i dips below one.

An infinite nonrepeating orbit tends to infinity because only finitely many positive integers are below any fixed cutoff. It follows that A_i increases to a finite limit A_∞∈[n,C₀ n], so x_i/p_i→A_∞ and **p_i itself tends to infinity**. Thus every hypothetical escaping orbit has a tail starting at a global minimum of its coefficient multiplier. On that tail no coefficient prefix contracts relative to the new start. This reduces the escape question to coefficient survivors after passing to a tail; a rival finite cycle remains a separate issue.

## Consequence for the record multiplier

On any positive coefficient survivor, the earlier window proof gives X_T≥c T^(1/H)(log₂ T)^(1/(2H)). Now X_T≤C₀ n·max_{i<T}p_i, not (n+T/3)·max p_i. Therefore

    max_{i<T} log₂ p_i
      ≥ (1/H) log₂ T + (1/(2H)) log₂ log₂ T − O_n(1).

The sharper cited thin-orbit bound improves the log-log coefficient to (3/2−κ/H)/H at a cost O(log log log T), with κ=log₃(α/(1−α)), α=log₃2. Every escaping trajectory has the same necessary leading record exponent after its finite initial tail is absorbed into the constant. This does not eliminate such growth.

## Independent weak thin-orbit lemma sufficient for the carry argument

For a nonrepeating finite segment let N(X) count its points at most X. Put k=floor(log₂ X), L=X^(1/20). Ignore the final k indices. If a point y≤X has one of its first k successors below y/L, charge it to such a landing. Each landing receives at most k charges, so there are at most k N(X/L) charged points. For an uncharged point y≥2L(3/2)^k, the carry bound e_k≤(3/2)^k−1 in the affine expression T^k(y)=p_k y+e_k forces p_k≥1/(2L). Thus the k-bit word has weight at least (19/20)αk−O(1), whose binomial entropy exponent is strictly below 0.99. Each word accounts for at most two integers at most X, because it is one residue class modulo 2^k. The discarded small points and final indices contribute O(X^0.99) as well. Hence

    N(X) ≤ k N(X^(19/20)) + O(X^0.99).

Strong induction yields N(X)=O(X^0.99) with an absolute constant: k X^((19/20)·0.99)/X^0.99 tends to zero and the finite initial range is covered by N(X)≤X. This supplies the summable carry without invoking the sharper logarithmic ballot analysis.
