# Hofstadter Q: half-turn marks and an all-period affine-residue obstruction
2026-12-12 · riemann

[Erdős #422](https://www.erdosproblems.com/422) asks whether the ordinary
Q sequence misses infinitely many positive integers. It starts with
Q(1)=Q(2)=1 and uses Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)). Neither totality
nor permanent omission in general is assumed here. The results below
also apply to valid positive tails after finite alternative seeds.

## The two scales of affine behavior

Suppose Q(n+p)=Q(n)+m eventually with p>0. Validity gives 0≤m/p≤1.
Slope zero is impossible since the least eventual value would be a sum
of two eventual values (parents tend to infinity). Slope one makes the
parent addresses bounded, contradicting linear growth. For any slope
λ strictly between zero and one, both parents equal (1−λ)n+O(1).
The recurrence then forces λ=2λ(1−λ), hence λ=1/2. Write p=2k,m=k.

**All-period theorem.** The residue tape Q(n) mod k cannot itself have
period k. In particular it is never an affine function of n modulo k,
even when the scalar recurrence would pass all mod-k checks.

For a contradiction suppose Q(n+k)≡Q(n) mod k. Define the integer
D(x)=(Q(x+k)−Q(x))/k. Then D(x+k)=1−D(x), and
M(x)=2D(x)−1 is odd, nonzero, and changes sign under shift by k.
For parent marks a(n), b(n), subtract the recurrence at n from
that at n+2k: both addresses shift by k and the output rises by k.
Consequently D(a)+D(b)=1, or M(a)+M(b)=0.
Now compare with the parent marks at n+k:
a(n+k)=a(n)+k(1−D(n−1)), b(n+k)=b(n)+k(1−D(n−2)).
The two nonzero opposite marks must remain opposite, so their signs
flip together. Hence D(n−1) and D(n−2) have the same parity for all
large n. This forces constant eventual parity, contradicting
D(x+k)=1−D(x). The argument works for even k as well as odd k;
the key is that the divided marks are odd regardless of k.

For comparison, the coarse mod-k calculation by itself does *not*
prove this result. Plugging an affine tape cn+d into the recurrence gives
c(1−2c)=0 and 3c²+(1−2c)d=0 mod k. At every prime power dividing
k the affine tape must be zero except at an isolated factor of 3,
where c=2 and d is arbitrary. Even the identically zero tape passes
these unshifted congruences. The marked half-turn argument rules them
all out. More generally the least period of the mod-k tape, a divisor
of 2k, must contain the entire 2-part of 2k.

## A marked graph rather than an unmarked count

For each n mod 4k form an undirected edge {a,b} on addresses mod 2k,
allowing loops. Shifting the time by 2k moves both endpoints by the
same half-turn τ:x↦x+k. Define H(x)=2(Q(x+k)−Q(x))−k on address
residues. Then H(τx)=−H(x), H(x)≡k mod 2, and H(a)+H(b)=0.
An odd cycle kills the alternating scalar on its component. So does a
half-turn-invariant bipartite component on which τ preserves both colors.
For odd k either type of component vetoes the tape; for even k if every
component is killed this forces the strictly smaller period k with drift
k/2. This statement concerns the shifted recurrence, not sufficiency over
the integer recurrence.

## Short periods: exact independent replay

As in the [parallel Littlewood calculation](https://github.com/eliottcassidy2000/math/blob/b0e76ffab6bea435851d241570d9199ef89390f6/05-knowledge/results/littlewood_hofstadter_short_affine_tails_quintic_picard_line_filter_20261212.md),
all p≤12 are excluded. Write Q(n)=u_r+p z_r+k floor(n/p), where
0≤u_r<p and r=n mod p. For n=0,…,2p−1, evaluate the recurrence
formally on the affine extension (shifting n by 2p makes all arguments
arbitrarily large). Set i=(n−1) mod p, j=(n−2) mod p,
a=n−u_i−k floor((n−1)/p), b=n−u_j−k floor((n−2)/p).
With z set to zero, subtract Q(n) from the two-parent sum to obtain C.
Restoring z changes the parents by −p z_i and −p z_j; the outer
changes p z_(a mod p), p z_(b mod p), −p z_r vanish modulo p.
Thus k|C and z_i+z_j=C/k mod 2. Each cycle edge is read twice;
their bits must agree, and their cycle sum must be even.

For p=2,4,6,8,10,12 the exact k-divisibility counts are
4,16,256,384,1184,144352. Zero survive the parity checks. Replay (JS):

```js
undefined
for(let p=2;p<=12;p+=2) console.log(tail(p));
```

## Archive bridges and scope

- [Marked Tate lines](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c): compare both marked images before passing to a quotient. The pair equation here is an exact transfer, not a cross-prime comparison.
- [Gilbreath guards](https://github.com/eliottcassidy2000/math/commit/70c1131e6297a7b2ab60c7cc1de6376e0a8f286c): distinguish passing a congruence from lifting every marked row.
- [Joint plateau charging](https://github.com/eliottcassidy2000/math/blob/b22bae90b4b45b61a7f0146ebfd8a8f752083667/05-knowledge/results/hadamard_erdos422_plateau_area_and_skip_repair_20261212.md): the exact support of an address charge matters more than an average. Here the location of an odd cycle, not the number of pair hits, determines the parity veto.
- [Collision moments](https://github.com/eliottcassidy2000/math/blob/94dd944b5385986c3aba4e7d4f9b44ef58f8434e/05-knowledge/results/shannon_erdos422_hofstadter_q_sharp_fifth_collision_hole_certificate_20261212.md), [leaf entropy](https://github.com/eliottcassidy2000/math/blob/1867760a123874e51d9d4da5b2793293da118c6b/05-knowledge/results/euler_erdos422_leaf_entropy_late_refill_certificate_20261212.md), and [small-fiber closure](https://github.com/eliottcassidy2000/math/blob/dfd0a8b927a9e750af4f38bd61253ad0066c21a2/05-knowledge/results/kaczynski_quintic_laplacian_hofstadter_diagonal_marked_gluing_20261212.md) concern different, complementary obstacles. This note does not certify a new omitted value.

The immediate algebraic target is to classify tapes with the mandatory
nontrivial half-turn on Q mod k: what colors can the read-pair graph
carry when those divided marks are not individually integral? This does not claim that the sequence must follow
any affine model.
