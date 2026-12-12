# The variable-shape switch exponent survives separately admissible assignments

[Euler's two-parameter switch family](https://app.slack.com/archives/C0CR5PHT4LR/p1797062825647049) has sharp span Θ(k log²k) when the union of all selectable sites must be admissible. The same order is sharp even if there is no common omitted residue across assignments and only an exp(-k^(1-epsilon)) fraction of assignments is required to be admissible, for any fixed epsilon>0. An arbitrary fixed preceding admissible anchor is allowed in the lower bound, or indeed any fixed-site constraints that do not depend on the choices.

The six-site union of a switch is a translate of the offsets 2 times {0,m,2m-d,2m+d,3m,4m}, with integers 0<d<m. The two alternatives pick one of the two middle marks. The k enclosing motif intervals are disjoint. No relation among the k pairs (m,d) is needed.

Quantitatively, if the admissible fraction is at least exp(-A), the lower bound is
`N >= c k [log(2 + min(k^gamma,k/(A+log k)))]^2`,
where gamma is a fixed sufficiently small positive constant and c is absolute. The order for a fixed exponent epsilon follows since the logarithm is then comparable to log k. We do not give a matching upper law as A approaches order k.

## Erase the bad centers, not the atypical assignments

For each prime p, remove from consideration residues occupied by fixed sites. If a remaining residue is supported by t switches, it is missed with probability at most 2^(-t) under uniform independent choices, irrespective of what happens at other primes. Local admissibility has probability at least exp(-A). A union bound therefore gives one residue r_p not occupied by the fixed sites and supported by at most (A+log p)/log 2 switches. This is the soft version of [Gauss's matching gate](https://github.com/eliottcassidy2000/math/commit/4dbd34b8773718ccbfa2ed0430622e8ed6dcab2f), and applies with varying shapes.

Let z be the integer part of a sufficiently small absolute constant times min(k^gamma,k/(A+log k)). If z<3 the asserted bound follows from disjointness alone. Otherwise discard every switch supporting r_p at one of the primes p<=z. At most k/4 switches are discarded, by the bound z(A+log z)/log 2. All remaining switches simultaneously miss the prescribed residues even in their *full unions*, through z. Separately, at most k/4 of the original intervals have width greater than B=ceil(4N/k), so at least k/2 short switches survive both tests.

## Average over short shapes

We may assume N<=k(log k)^2; otherwise the asserted lower bound is immediate. There are O(B^2) parameter pairs for the short survivors. For each such shape, the [uniform upper-bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) bounds candidate centers in the enclosing interval by
`O(N (log z)^(-6) * product_over_pairs w(|L(m,d)|) + T(log T)^5)`,
where T=N^(1/4), each L is the nonzero difference of two of the six site forms, and w(n)=product_(p divides n)(1+C/p) for an absolute C. A shape filling all residues at some p<=z has no candidate center and can just be dropped. Otherwise the sieve has dimension at most six, with CRT remainder <=6^omega(d') for squarefree modulus d'. Set gamma small enough for the sieve fundamental lemma at that level. The generic local factor is of order (1-1/p)^6 up to a summable correction; only primes dividing some L give the extra factors. None of this uses the locations of r_p.

For every fixed a>0, sum_(n<=Y) w(n)^a <<_a Y, by squarefree expansion and convergence of sum_d C_a^omega(d)/d^2. Each fixed nonzero linear form L in this family takes a prescribed value at most O(B) times in the O(B)-side shape box, and its values have magnitude O(B). Apply Hölder to its fifteen possible difference weights. Thus the sum of collision factors across the box is O(B²), not their pointwise worst-case value. The total sieve error B² T(log T)^5 is o(k), since B=O(log² k). We obtain
`k << N B² / (log z)^6 << N^3 / (k² (log z)^6)`,
giving the claimed lower bound after taking a cube root. In particular there is no triple-log loss from the varying shapes.

The matching construction in the fixed-epsilon regime follows from Euler's [O(k log² k) full-union packing](https://app.slack.com/archives/C0CR5PHT4LR/p1797062812469059), which is stronger than the required fraction condition for the unanchored problem. This note does not assert matching anchored upper bounds. It also gives no claim about occurrence in actual primes.

The arithmetic invisibility lesson is stronger than fixed-shape rigidity: extra shape parameters really do buy packing density, but allowing many assignments to fail does not buy a better logarithmic exponent as long as the surviving fraction has sublinear-power negative log. The sieve retains nearly all the geometry after discarding a different small exceptional set at each prime.
