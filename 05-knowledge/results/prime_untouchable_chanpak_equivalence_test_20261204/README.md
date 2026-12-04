# Testing a prime-untouchable / Chan–Pak equivalence

This follows the [aliquot gap pair and even-source gate](../aliquot_untouchable_pair_sevenfold_dyadic_barrier_20261204/README.md), the [atomic spectrum reduction](../atomic_symmetry_descent_20261117/ATOMS.md), and the [sevenfold Mersenne construction](../chanpak_changed_contacts_20261117/MERSENNE.md). No implication between the two global conjectures is proved here.

## 1. Compare the exact universal statements

Let A(p) assert that some n has s(n)=p, and B(p) assert that both p and 7p are Hamiltonian-path counts of tournaments, for primes p≥11. Then the two conjectures are exactly

    only 2 and 5 are prime untouchables   iff   A(p) for all primes p≥11,
    Chan–Pak                            iff   B(p) for all primes p≥11.

The first line uses s(4)=3 and s(8)=7 and the proven gaps 2,5. The second is the existing prime/sevenfold atom reduction, with all small atoms supplied. The ordinary operation is ordered join, which multiplies path counts. In a target 7^a m, 7∤m, pair off 7s using 49 if a is even, and if a≥3 is odd use 343 once and 49 thereafter. When a=1, use 7p if m has a prime divisor p≥5; otherwise the only non-gap option has m=3^b with b≥2 and is obtained via 63. Then multiply the remaining ordinary prime witnesses. The known 7 and 21 exclusions and Rédei parity complete the reduction. See [Chan–Pak, §6](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

For clarity, the small carry counts 35,49,63,343 were independently checked with these outgoing bitmask rows (labels start at 0):
    
    35:  18,116,121,115,96,65,1
    49:  10,116,121,114,97,65,1
    63:  246,252,248,49,224,192,136,8
    343: 230,52,152,211,161,204,150,2

The recurrence is F({i},i)=1 and F(S,i)=sum F(S−{i},j) over j→i; sum over terminal i. The counts 3 and 5 come from a directed triangle and the four-vertex triangle with one vertex replaced by a directed pair. For a prime p≥11 each of the two nontrivial target checks is necessarily a **strong-core** check: p is prime, and 7p cannot factor into attainable counts because a factor 7 is forbidden. Other SCCs must be singleton padding since every nontrivial strong tournament has at least two paths by a Hamiltonian cycle and hence at least three by parity.

This makes the same-prime equivalence A(p)↔B(p) a precise sufficient route to the global equivalence. It is stronger than the logical equivalence of the two universal statements, so a global implication could also use a different index or a structured search. The forward transfer has to produce both lanes, or separately prove a sevenfold constructor. One cannot get the latter just by ordered joining with a tournament of count 7.

## 2. One complete shared rail, and one sharp failure of a proposed lift

For every k≥4, the three statements
`s(2^k)=2^k−1,quad H=2^k−1	ext{ is realizable},quad H=7(2^k−1)	ext{ is realizable}`
hold. The unscaled construction is the [three-back-arc Fibonacci fan](../../../01-canon/theorems/THM-4748-two-reversed-arcs-exact-path-counts-the-seven-mod-eight-lines-and-the-mersenne-side-three-arcs-from-transitivity.md) and the scaled one is the [sevenfold seam](../chanpak_changed_contacts_20261117/MERSENNE.md). Thus the pointwise test succeeds on every Mersenne prime ≥31, and in fact the certificates exist for all k≥4 whether or not the target is prime. This is not a claim of infinitely many Mersenne primes. The exception at k=3 is decisive: s(8)=7 is already a witness while H cannot be 7. The original row s(5·2^k)−1=7(2^k−1) is *shifted*, and its unshifted values are all even.

**New fixed-core obstruction.** Fix any odd core u. Among sources 2^a u with a≥1, at most one can have an **unshifted** aliquot sum on the sevenfold Mersenne rail, even if the rail index k is chosen independently of a. For an odd target the odd core must be an odd square (σ is odd). Put D=σ(u), W=2D−u, so
`s(2^a u)=W·2^a−D.`
The case u=1 intersects only at a=3,k=1: the equation is 2^a=7·2^k−6, and for k≥2 its right side is 2 mod 4 but exceeds 2. Otherwise u≥9, hence D−7>0 and W>D. In an equality W·2^a−D=7·2^k−7, one must have k>a: for k≤a, the left affine term exceeds the right by at least (W−7)·2^a−(D−7)>0. Then
`2^a(W−7·2^(k−a))=D−7`.
The parenthesis is odd, so a=v2(D−7) is forced; that fixes k if it exists. In particular no fixed finite bank of odd cores gives an unshifted even-source lift of this infinite ray. The normalized sequence from core 5 does not contradict the obstruction.

A bounded check using u=v²≤7(2^k−1) (s(n)≥n/2 for even n) gives the only even-source hits for k≤22 as 8→7 and 18→21. This check enumerates odd v, handles v=1 separately, and tests only the forced a from the proof. It does not exclude even sources for other k. Nor does it exclude odd sources: for instance s(5·43)=49.

## 3. What a source-faithful transport would have to preserve

The correct coprime arithmetic carrier can be written as a two-state triangular matrix:
    
    D(n) = [[n, s(n)], [0, σ(n)]],
    D(ab) = D(a) D(b) when gcd(a,b)=1.

The off-diagonal equality is s(ab)=a s(b)+s(a)σ(b)=a s(b)+b s(a)+s(a)s(b). Equivalently, if s(a)=s(b), every common fresh coprime prime extension q recovers the hidden difference: s(aq)−s(bq)=a−b. This is the [older source-faithfulness obstruction](../session73_paid_root_exception_budgets_20261027/session73-arithmetic/REPORT.md) written as a transfer matrix. Raw tournament path counts under ordered join instead supply a one-state multiplicative carrier. A literal identification of both arithmetic diagonal entries as ordinary tournament Hamiltonian-path counts cannot work at an odd target: n and σ(n)=n+s(n) have opposite parity, whereas every ordinary tournament count is odd. This rules out that specified direct two-state model, not more general encodings with rooted or marked ports.

The Goldbach identity also does not simply produce a tournament closure rule. It represents an odd target m by p+q+1 from an unlike-prime source pq. A universal tournament addition rule accepting any two attainable prime counts and producing p+q+1 would produce the impossible 21 from 3 and 17, both attained. Conversely, if a Goldbach-type constructor is restricted to prime targets ≥11, that counterexample no longer applies, and whether a suitable ported transfer exists is an actual open proof target. The Petersen star tells the same story in a different language: a marked output 7 or 21 need not be the full count; closure introduces additional odd cycles.

The forward research problem is therefore to turn an actual aliquot witness s(n)=p into **two ordinary counts** after controlling ports and all closure terms (or to get one count and prove a general companion transfer). The reverse problem is to recover an actual integer source for p from suitable tournament certificates rather than extract only a sum of abstract weights. The Mersenne rail is an exact test family and the fixed-core obstruction identifies one architecture that cannot do it. No equivalence follows without one or more new witness transports.
