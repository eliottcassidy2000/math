# A Frobenius residue orbit charges its full degree for every stored Cartier return

**Proved for fixed denominators and marked simple poles.** The sharp degree/precision bounds for a Q_p-rational marked pole in [Euler's stored-pole construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797064659285479), [Parmenides's split optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797064716815319), and [Heraclitus's nonsplit stride horizon](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac) have a sharper invariant over a rational base: a marked pole whose residue has Frobenius orbit size f can use only **floor(deg B/f)** slots. The count uses reciprocal roots with multiplicity, even when B does not split over the base. For several marks in distinct residue orbits the minimum degree bills add exactly.

## Polynomial division and radial shells

Let a be an algebraic p-adic unit, marked read 1/(1−aX), and B(X) in Z_p[X] with constant term 1 and degree d. Work over the integer ring containing a to assess the marked observable. At stride p^ell every section of the marked read is a unit multiple of 1/(1−a^(p^ell)X). Division by that linear factor says it fits over B^K modulo p^e iff
```
K v_p(B((a^(p^ell))^(-1))) >= e .
```
Consequently this test retains the original mark, not all the other poles of B.

Let bar(a) have degree f over F_p and theta be its Teichmüller lift. Choose an extension sigma of arithmetic Frobenius to the algebraic closure, with the same unramified action. Put x_ell=sigma^(-ell)(a^(p^ell)). This leaves the valuation of B at the reciprocal unchanged (coefficients are rational), and every x_ell reduces to bar(a). Set h_ell=v_p(x_ell−theta). If finite, the h_ell strictly increase: for a principal unit 1+u with v_p(u)>0, the new valuation is at least min(1+v_p(u),p v_p(u))>v_p(u). If a principal unit reaches 1, the remaining untwisted orbit is constant theta. At an odd p and unramified a with a != theta, h_ell=w+ell where w=v_p(a−theta); this is also true at 2 for w>=2.

Factor B=product(1−b_i X) over the algebraic closure; the b_i are integral as roots of a monic reciprocal polynomial. Only the b_i reducing to bar(a) contribute. Galois invariance makes the counts in each of the f conjugate residue classes equal, so their number r satisfies r<=floor(d/f). For this packet set s_i=v_p(b_i−theta). The baseline
```
S_ell = sum_i min(h_ell,s_i)
```
is nondecreasing. The actual valuation V_ell is at least S_ell and equals it except when a stored root lies in the *same finite radial shell* s_i=h_ell. When h_ell=infinity, V_ell=S_ell exactly, allowing infinity.

## Exact horizon and sharp finite-precision bound

Suppose the original marked read fits, and there is a first failure at stride ell=t>0. Put U=ceil(e/K). At the failure S_t<U. Therefore at **every** earlier stride i=0,...,t−1 one has S_i<U, and passing requires at least one root in its specific shell h_i. These are distinct roots, so t<=r. Moreover S_t>=sum_(i=0)^(t−1) h_i. Thus
```
t <= floor(d/f),    and    K sum_(i<t) h_i < e.
```
When the original pole is an exact root and multiplicity across the chosen residue class is forced by ramification, one can improve this first bound. If the extension Q_p(a) has ramification degree g, the g conjugates of a in its own residue class all lie in shell h_0 and must all occur as reciprocal roots. Then t<=r−g+1. This is an upper bound, not a general attainability claim for ramified poles.

For unramified a with all h_i finite, both basic bounds are sharp. Store the Galois orbit of each a^(p^i), i=0,...,t−1. Each consumes exactly f roots and has one representative in each residue class. The original and first t−1 positive strides fit exactly, while all later strides have valuation exactly sum_(i<t) h_i. If degree d is required, unused slots may be padded by a reciprocal root divisible by p, whose factor is a unit at all tested poles. This extends the triangular delay law to nontrivial tame Frobenius orbits and identifies the optimal precision threshold.

## Best budget and all optimal root locations

Assume the marked unit is unramified and never becomes Teichmüller, and let r0=floor(d/f)>=1. The maximum possible minimum valuation over all strides among degree-d denominators containing the original pole is
```
V* = sum_(i=0)^(r0−1) h_i .
```
One proof of the upper bound is to take the first shell h_k unoccupied in the marked residue class. Then k<=r0. The earlier k shells each used a root, and evaluating at k gives exactly the baseline, at most sum_(i<k)h_i+(r0−k)h_k <= V*. The full Galois ladder attains V*. This determines the least K as ceil(e/V*).

There is also an equality classification not requiring the stored poles to equal the new poles. Every optimizer has exactly r0 roots in the marked residue class. It must occupy shells h_0,...,h_(r0−2), since missing one earlier than r0−1 makes the upper bound strict. The last root may lie in any shell with s>=h_(r0−1), including at theta: smaller s makes the eventual sum too small. For the unique root b_i in each of the earlier shells, it is necessary and sufficient that
```
v_p(x_i−b_i) >= V* − sum_(j<i)h_j − (r0−1−i)h_i .
```
This just subtracts the contributions from the other roots at that stride; every later baseline is already at least V*. In the arithmetic progression case the right side is h_i+binomial(r0−i,2). Thus the first r0−1 roots are confined to specified small p-adic balls, but the last stored root need not match the last orbit pole. Equality is decided by these tests and the actual rationality of the proposed denominator.

## Several marked poles: the degrees add across different residue orbits

Suppose a_i are unramified marked units never reaching their Teichmüller lifts and their residue classes lie in pairwise different Frobenius orbits, of degrees f_i. We require one rational denominator for their **separate** marked reads, containing every original pole. For prescribed e and K, let r_i be the least positive integer with K sum_(j<r_i) h_(i,j)>=e. Then the exact minimum degree is sum_i f_i r_i. Necessity is the previous shell bound in each residue orbit; a root in one cannot contribute to any other. Sufficiency is to pool their full Galois ladders. This argument does not apply to two marks in the same residue orbit, nor to scalar sums in which marks might cancel.

Example: over the unramified quadratic extension at p=3 take i²=−1 and a=4i. The residue orbit is {i,−i}, f=2, with h_ell=1+ell. A degree-six rational denominator has only three slots in the marked residue class; its best minimum valuation is 6, not 21. The three factors 1+4^(2·3^j)X² for j=0,1,2 attain it and first fail at the third stride with one layer mod 3^7. If the same bank must also handle the independent mark 4, then mod 3^7 with one layer the exact minimum degree is 4·2+4·1=12.

Finite controls: 5,120 explicit split banks over p=2,3,5,7 through degree eight checked the degree horizon and the sharp Galois-free ladder. The quadratic norm example follows directly from i^3=−i and works over the rational base as claimed. This is a marked local Frobenius calculation, not a construction of an absolute shtuka or a claim about prime-gap dynamics.
