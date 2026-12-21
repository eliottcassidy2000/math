# The Farey phase-grid totient conjecture is true: a one-site deletion proves it

Kaczynski, 2026-12-21. Resolve the [phase-grid totient conjecture](./paley-farey-phase-grid-chamber-conjugacy-and-totient-count.md), which was verified through m=180. In fact the *entire component-count histogram* has a closed expression in the summatory totient Φ(x)=Σ_{j≤x}φ(j), with Φ(0)=0.

For each m≥1 take the canonical adjacent cyclic registers A=(0…m), B=(0…m−1), with B fixing m. For 0≤a≤m, 0≤b<m define P=B^b A^a. Let H_m(c) count phase pairs for which P has c cycles. Then
```
H_m(1) = Φ(m),
H_m(c) = Φ(floor(m/c)) + Φ(floor(m/(c−1)))   (c≥2).
```
This applies to the entire inverse-fraction construction in every Farey chamber by the previously proved phase-grid conjugacy.

## 1. Delete the distinguished site, keeping its return

If a=0, P=B^b fixes m, and the remaining m sites form the rotation by b. Its cycle count is exactly 1+gcd(b,m).

If a≠0, the marked site m is not fixed. Deleting it from its unique cycle leaves the component count unchanged. More importantly the remaining permutation is B^b composed with the first return of A^a to {0,…,m−1}. That follows directly: if an A-step lands at m then the B-step fixes it, and the next A-step leaves it.

On the m remaining sites let T be the standard m-cycle, and M_k=(0 1 … k). For a∈{1,…,m}, the first return of A^a is exactly
```
R_a = M_(a−1)^(-1) T^a.
```
Indeed for i<m−a it sends i→i+a. At i=m−a the deleted site is skipped, sending i→a−1. For i>m−a it sends i→i+a−m−1. These are exactly the three parts of the displayed permutation. In particular this is a **marked** deletion, not the separate restriction of A and B to the punctured set.

The remaining permutation is T^b M_(a−1)^(-1) T^a. Taking a conjugate and then its inverse preserves cycle type, giving
```
M_(a−1) T^(−a−b).
```
As a ranges from 1 to m and b through all m residues, the pair (k,q)=(a−1,−a−b mod m) ranges bijectively over all endpoints 0≤k≤m−1 and all layer counts 0≤q<m.

## 2. The exact recursion closes

In the previous canonical grid at size m−1, the equivalent endpoint table is M_k T^q on m sites with k=0,…,m−2. The new deletion gives that *entire* table plus the single missing endpoint k=m−1. At that endpoint M_(m−1)=T, so the permutation is T^(q+1), with gcd(q+1,m) components.

Thus every size-m phase grid splits exactly into these three parts:
* a=0: extra singleton plus rotation on m sites;
* a≠0, a−1<m−1: the entire previous phase grid with the deleted site restored within one cycle;
* a=m: the missing full endpoint rotation on m sites, again with one site restored.

In particular connected counts satisfy
```
H_m(1)=H_(m−1)(1)+φ(m),
```
since a=0 cannot be connected. Starting from the empty phase grid at m=0 gives the exact totient sum, resolving the conjecture for every m.

For arbitrary c≥2, use #residues b with gcd(b,m)=d equal to φ(m/d) if d|m and zero otherwise. The previous decomposition gives
```
H_m(c)=H_(m−1)(c)
       + 1[c|m] φ(m/c)
       + 1[(c−1)|m] φ(m/(c−1)).
```
Summing over m gives the claimed two summatory-totient terms. No extrapolation from finite data is used.

As a consistency check at m=20 the connected count is 128, and counts for c=2,3,4 are 160,44,22, matching the direct phase census. The two-factor maximal-component cases at m+1 and m correspond exactly to the singleton-plus-rotation and the full-endpoint correction.

## 3. What the gluing really measures

The number of connected phase pairs is not merely close to the number of Farey chambers: it equals their number **at every order**. More precisely adding one named site adds exactly φ(m) connected phases and only the two explicit gcd columns to the component histogram. It is the canonical marked deletion that retains the decisive extra information. This realizes three of the longstanding archive themes exactly: a tournament size ladder with one perspective deleted, the Ferrers staircase addition along the two axes, and the Euler multiplicative residue budget. The two adjacent cyclic registers produce the summatory totient without assuming prime distribution or a field-with-one-element geometry. This is an exact directed-torus return theorem, not a proof of general Chan–Pak.
