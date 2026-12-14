# Short Type II banks: a finite rational menu collapses to one chart

**Scope.** For Erdős–Straus (#242), fix the numerator (m=4); below the same argument works for every fixed integer (m\ge4). The result obstructs a specific way of making Fermat's rational banks denser. It does not assert that arbitrary primes admit these charts, bound their general Type II counts, or prove #242.

## Model and theorem

Fix a finite menu R of distinct reduced signed nonzero fractions u/v (v>0). For a window [1,K], let p>mK² be prime. A *total assignment* chooses a label ρ(Y)=u/v in R for every row Y, with vp≡u mod D_Y=mY−1. No periodicity, measurability, or rule for choosing labels is assumed; p and the assignment can vary with K. A Type II witness in row Y is an unordered triple (x,pY,pZ) with Y≤Z, p∤x, and m/p=1/x+1/(pY)+1/(pZ).

**Theorem.** As K tends to infinity, uniformly over such assignments, some one menu label occupies K−o(K) rows. The count of short Type II witnesses is at most (1+1/m)K+o(K). The coefficient is sharp over menus; a singleton −m or −1/m attains it along prime CRT banks.

## 1. Shared prime incidences force agreement

Call a prime good if it divides neither m nor any nonzero cross determinant u_i v_j−u_j v_i of the menu. Only finitely many primes are excluded. For a good prime ℓ, all rows with ℓ | D_Y must have the same label: the two congruences at ℓ would otherwise force ℓ to divide their cross determinant. This argument does not divide by v_i.

Choose any finite nonempty set S of good primes. For K≥max(S)², each pair ℓ,ℓ′ occurs together in some row: solve mY≡1 (mod ℓℓ′) and take its least positive solution. Thus across every row touched by S the label is one common value, as the overlap rows also have labels. If P=∏_{ℓ∈S}ℓ, the number of untouched rows is at most
```
K ∏_{ℓ∈S}(1−1/ℓ) + 2^|S|
```
by inclusion–exclusion (each intersection is one class modulo the product). Divergence of the sum of reciprocals of the primes makes the product arbitrarily small using fixed finite S; then take K large. This argument is uniform in p and all assignments. This also gives a robust version for incomplete assignments. If U rows are unlabeled, every pair in S still meets on a labeled row whenever floor(K/(max S)²)>U, because its CRT class contains at least that many rows. Thus U=o(K) still forces a single label on K−o(K) rows. For counting *all* witnesses, an unlabeled row lacks the finite-menu bound. It nevertheless has O(log(2K)) candidates by the archived Euclidean meter: for r the least residue of −p modulo D_Y, write rc−a=jD_Y. Then j/c is reduced, lies below r/D_Y, and differs from it by a/(D_Y c)≤Y/(D_Y c²)<1/(2c²). It must be a convergent, and its denominator determines a. Consequently U=o(K/log(2K)) suffices to preserve the sharp count bound on all rows. U=o(K) alone proves label consensus and the bound for witnesses on labeled rows, not the unrestricted count.

## 2. Density of rows really does control the count here

From the [short-window parametrization](https://github.com/eliottcassidy2000/math/blob/1980bf7a5efc812c131e4b10d79b9bc8f62392d5/research/ramanujan_erdos_straus_short_type_ii_continued_fractions_prime_banks_20261213.md), a witness uses Y=ach, gcd(a,c)=1, with D_Y dividing a+pc. On a row labeled u/v it is therefore a candidate for
```
va+uc = j(mach−1).
```
Actual witnesses inject into these candidate triples, even when v is not invertible on a row. We only need the count of candidates for the upper bound.

[Fermat's square-divisor ray proof](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md) applies directly to this equation, independently of the existence of a prime for the entire window. For clarity, for j≠0, division by Y bounds |j| by floor((v+|u|)/(m−1)), and bounds at least one of ah,ch by floor(2 max(v,|u|)/(m−1)). In the bounded-ah case, write c(jmah−u)=va+j; except when both sides vanish, c is bounded too. In the vanishing case j=−va and u=−mv a²h, so v=1 by reduction and a²h=|u|/m. This makes one ray per square divisor a². The bounded-ch case is the mirror. The j=0 ray occurs only at u<0 and (a,c)=(|u|,v).

Each ray contributes at most one candidate per row. There are finitely many rays and exceptional triples for each fixed fraction, thus a uniform per-row bound over the finite menu. The exceptional o(K) rows can contribute only o(K) witnesses. For the common label, the zero-quotient ray contributes slope 1/(|u|v) for a negative label. If a square-divisor family also exists, set Q=max(|u|,v)/m, so the zero-quotient slope becomes 1/(mQ). The extra slope is ∑_{a²|Q} φ(a)/Q=d/Q, where d is the maximal integer with d²|Q. It is at most 1, with equality at Q=1. This gives the asserted upper bound. For −m or −1/m, denominators and numerators are units modulo every D_Y, so the candidate condition is exact and Dirichlet gives prime CRT banks for every K. Both slopes are then attained.

## 3. An exact finite gluing test for prescribed patches

For any partition of [1,K] into sets A_i with proposed labels u_i/v_i, let L_i=lcm(D_Y:Y in A_i). Necessarily gcd(L_i,L_j) divides u_i v_j−u_j v_i. If each v_i is a unit mod L_i this is also sufficient for integer p, by generalized CRT. When each u_i is also a unit mod L_i, Dirichlet supplies arbitrarily large prime p.

As one instance, let the A_i be residue classes mod a fixed q, with B=floor(K/q)≥1. Every positive d≤B coprime to mq divides some D_Y in each class (solve both congruences with Y≤qd). Hence each gcd(L_i,L_j) is divisible by lcm(d≤B:gcd(d,mq)=1). Once that modulus exceeds twice the square of the height bound, *every* label is the same, not just almost every label. For an arbitrary partition there is no such claim.

**Atlas transfer.** The [divisor–quotient card](https://github.com/eliottcassidy2000/abstract-structures/blob/df16e354ad5a544700f49a059df488c3d820f248/concepts/divisor-symmetry-unit-quotient/README.md) suggests counting rays only after keeping the quotient. The new operation is to glue local charts by shared distinguishing moduli first, then transport a density bound only if the per-row fiber count stays uniformly bounded. Either totality or bounded fibers can fail in a larger model. This leaves growing-height/unbounded menus and larger unlabeled sets as possible next models; it does not measure them.
