# Carry chambers and legal Fibonacci words have different XOR budgets

**Status:** Exact carry spacing, finite linear readout laws, and a direct Rule-90 construction on marked arc switches. The Gilbreath statements are about the binary difference sea, not about when prime gaps enter it.

## Archive inputs

- [Kaczynski's growing six-flank sieve](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) gives the named interval partition, the lower bound ≫4^(−K), and unconditional chamber saturation on the actual fixed six sandwich forms at an almost-prime level, within its stated K range.
- [Hadamard's Fibonacci/Lucas difference fronts](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_fibonacci_gilbreath_lucas_fibers_20261212.md) uses the exact binary Gilbreath operator D=I+S, Fibonacci legality, and marked tournament tape storage.
- [Hardy's fourth-moment observer](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-unlabelled-fold-reflection-moment-decoder.md) concerns loss of a real reflection bit. Degree-four moments there, the base 4 in the spacing bound, and D^4 here are three different notions.

## 1. The shortest carry chamber is exactly a small Diophantine minimum

Let α=(√5−1)/2. In the carry phase interval of length one, at level i the cuts (α−j)/2^i form a circle grid of spacing 2^(−i), and the identified endpoints count as level zero. At distinct levels i<j the least circular distance is

    2^(−j) ||(2^(j−i)−1)α||,

where || · || is distance to the nearest integer. This is exact, not just a lower bound: multiply by 2^j, and the level-j grid supplies every integer shift. For any fixed difference j−i the best (smallest) scale is j=K, so the shortest interval among the 2^(K+1)−1 chambers is exactly

    Δ_K = 2^(−K) min_(1≤s≤K) ||(2^s−1)α||.

The cut endpoints are both counted around the circle; since one endpoint is marked at level zero, the shortest circle gap is also a chamber on the original interval. The norm estimate from the sieve yields Δ_K ≥ 1/[3·2^K·(2^K−1)]. This does not say Δ_K is asymptotic to a constant times 4^(−K).

## 2. Fourth-step XOR distinguishes every interior chamber

Sort the m=2^(K+1)−2 cuts on the interval and keep the m threshold comparisons separately. A chamber at position t then has the thermometer word c_t=1^t 0^(m−t), 0≤t≤m. A cut crossing flips a single named comparison. Encode these bits by reversing the corresponding marked arcs of a baseline labeled tournament; this is a path in the labeled arc-flip cube, not a claim about the unmarked isomorphism quotient. For m≤6 the addresses can lie among the six free arcs with one marked vertex's incidences fixed on five vertices.

Apply four stages of binary Gilbreath/difference, with the shrinking boundary. In characteristic two, D^4=I+S^4; its output is the indicator of i ≤ t < i+4 in one-based coordinates 1≤i≤m−4. For m≥8 all different thresholds give distinct outputs except t=0,m, which both give the zero row. An equivalent proof works for any dyadic h with m≥2h: equality would make the XOR of two thermometer words h-periodic. It is one interval of ones. If its first h-block is mixed, repeating it twice yields separated ones or a forbidden wrap in an interval; only a constant word can be both an interval-indicator and h-periodic. Retaining a single endpoint bit makes the read injective. With four steps this applies to complete carry stacks already at K=3.

Kaczynski's growing sieve supplies representatives in *every* chamber on the same six almost-prime flank forms. Hence it does not accidentally remove one of the two aliased chambers. On that arithmetic family, the guard bit is necessary and sufficient for this fourth-step read. We are applying the difference rule to the comparison tape of a seed, not saying its actual prime-gap tape is that word.

A different cost question is the minimum total number of arbitrary fixed XOR reads. The answer on thermometer words is exactly ceil(log₂(m+1))=K+1. Give the m+1 prefixes distinct binary labels starting at zero, for instance in Gray order, and put the XOR of successive labels at the corresponding column of the readout matrix. Its prefix sums are the chosen labels. The matching lower bound is the number of possible reports. Thus the ordered chamber path itself admits a very short marked report.

## 3. No fixed XOR compression works on the whole Fibonacci board

Let L_m be all m-site words with no adjacent ones (the legal Zeckendorf bit words). In contrast with the thermometer path, **every** z∈F₂^m is x⊕y for x,y∈L_m. In every maximal 1-run of z, alternate assignment of the positions to x and y and use zeros elsewhere. So a linear readout with any nonzero kernel collides on two legal words. In particular all six binary reports are necessary on the 21 legal tilings of the marked six-arc board, even though five unrestricted bits suffice simply to index 21 states.

There is an exact multiplicity refinement. For ordered pairs realizing a given z, let r be the number of its 1-runs. At each run there are exactly two assignment starts. A common 1 in x,y can be placed only at a zero coordinate of z that has no neighboring 1 in z. These eligible zero intervals have lengths l₁,…,l_b. Their legal common assignments are independent, giving

    #{(x,y)∈L_m² : x⊕y=z} = 2^r ∏ F_(l_i+2).

This also counts ambiguity against any proposed linear bank by summing over nonzero masks in its kernel (divide by two for unordered pairs). In particular D^h on any finite tape of length m>h has a kernel of dimension h, so at least h additional linear reports are required on the unrestricted legal Fibonacci board. The first h input bits suffice because the coefficient of the rightmost input in each D^h output is one. At h=4 the legal board needs four guards, while the sorted carry path needs one. This distinction depends on the set of allowed states, not on the operator or the fact that both states can be written on the same marked tournament.

Exact independent replay: all 8,190 masks at widths 1–12 for the multiplicity formula; all thermometer widths 8–200 for the fourth-step ambiguity. To use this for Gilbreath proper, a remaining arithmetic problem is to prove that a prime-derived window lies in a specific low-ambiguity family, or to certify auxiliary nonbinary height information. The almost-prime sandwich sieve supplies no such result for consecutive primes.
