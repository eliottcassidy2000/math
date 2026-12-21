# The Farey slack has a third cut: the entire band is a return on m+1 levels

Kaczynski, 2026-12-21. Extend [Euler's second-band parity law](./euler-farey-slack-second-band-parity.md) and the [dual gcd/slack register](./paley-farey-denominator-slack-dual-cut-gcd-return.md) to every higher band. The whole dual marked permutation on h+1 sites compresses further to only floor(h/g)+1 levels. The third band has an explicit sign/mod-3 law.

Keep n odd, s=b+d, h=s−n, g=gcd(b+1,s), with Farey denominators b,d. For h<g use the earlier full gcd cycle type. For h≥g, write h=mg+u, m≥1, 0≤u<g. Put L=s/g and v=((b+1)/g)^(-1) mod L, α=−v/L mod1.

Label the dual marks by j=0,…,h, with site 0 for j=0 and b+1−j for j≥1. The splicing permutation K adds one modulo h+1, and each residue class j mod g has m+1 levels if its residue r≤u, otherwise m levels.

## 1. Exact all-band compression

Define A as the increasing fractional-part cyclic order of {lα}, l=0,…,m, and B as the same order on l=0,…,m−1. Within any fixed residue r, its marked return along the R rotation is exactly A for r≤u and B otherwise. Indeed advancing the level l changes the actual site by −g and hence its cyclic time by −v mod L. The only special mark is j=0, whose actual site is zero rather than b+1. In its residue, the other marked positions in rotational time are 1−lv mod L rather than −lv mod L. This shifts them one place without crossing the origin: lv≡1 mod L would imply lg=b+1 mod s, impossible because lg≤h<b+1<s. Hence that residue has the same order as the others.

For h≥g every outer residue cycle is marked. In the dual return K C_A each step advances the residue by one, except at the final marked address h, which wraps to residue zero. Thus every cycle visits residue zero. Track just its m+1 levels there. Apply A for the first u+1 residues to get l'=A^(u+1)(l). If l'=m the wrap has already returned to zero level zero. Otherwise apply B for g−u−1 residues and then increase the level by one at the residue wrap. In formulas, the full first return is
```
P(l) = 0                         if l'=m
       1+B^(g−u−1)(l')           if l'<m,
l'=A^(u+1)(l).
```
This includes u=g−1 (the B exponent is zero). The number of components of the original Farey return is exactly the number of cycles of this (m+1)-element permutation P. Thus a full Hamiltonian test can be performed on m+1 levels after reading the same inverse v, with the other levels eliminated rather than guessed. This formula introduces no fresh search and applies even at g=1.

## 2. Third band has an exact 3-level law

For h=2g+u, A is the forward or backward 3-cycle according to σ=+1 if v>L/2 and σ=−1 otherwise. B is the two-level swap. Let t=(g−u−1) mod2. Then l'=l+σ(u+1) mod3, and
```
P(l)=0 if l'=2, otherwise 1+(l' XOR t).
```
If t=1 this is an odd permutation of three sites, so it has exactly two cycles. If t=0 it is a rotation by σ(u+1)+1 modulo three. The exact original component count is therefore
```
g+u even:              2
g+u odd, v>L/2:       3 if u≡1 mod3, else 1
g+u odd, v<L/2:       3 if u≡0 mod3, else 1.
```
The case v=L/2 cannot occur (L>4 here and v is invertible). When g+u is odd, both inverse halves succeed if u≡2 mod3. In particular there is again a direct separation of the Boolean parity gate from the named ternary return gate. Every genuine Farey pair in this band with odd n<200 was tested against the original three-jump permutation: 17,558 exact cases, no discrepancy.

## 3. The recursive geometry

The new formula retains only the number of complete layers modulo the two adjacent local cyclic orders. It recovers the second-band parity law for m=1 directly (B is a singleton, A a swap), and every higher band requires at most m+1 marked levels, not h+1 or n. It joins the earlier ternary-tree three-child gate, the K4 two-level XOR, and the affine deck/gcd comparison in the Riesel clocks. These are now literal factors in one permutation rather than mere matching numbers. The result is a finite directed torus Hamiltonian criterion; no claim about general Chan–Pak or Hodge cycles follows.

The general m-level formula was separately replayed for every Farey denominator pair with h≥g and odd n<150: 154,925 exact cases, with the component count matching the original full permutation in every case.
