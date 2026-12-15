# Moment rank forces ten spills in rank eight, and gives higher-rank lower bounds

Continue the [rank-six support-spill example](https://github.com/eliottcassidy2000/absolute-shtuka/commit/e515b1430c03a1c1dd94b05fd6e92ad8a171fdff). Let (q=\sum_{i=1}^{m}x_{2i-1}x_{2i}) on (\mathbb F_2^{2m}), m≥3. Suppose f is an integral virtual sign character, f(0)=0, divisible by 4 everywhere, and (u=f/4\equiv q\pmod2). A spill mark is a zero of q at which u does not vanish. In fact the bounds below count only the stronger event u≡2 mod 4 there.

For rank eight (m=4), the exact minimum is **ten** spills. The leading word has 120 nonzero marks, so the exact erasure count for that word is **130**, not 120. In all m≥4 the spill lower bound is
$$
2+\sum_{k=0}^{\lfloor(m-3)/2\rfloor}
 \binom{m}{m-3-2k}2^{m-3-2k}
 \sum_{\substack{0\le i\le k\\ i\equiv k\pmod4}}
 \left(\binom{2k+3}{i}-\binom{2k+3}{i-1}\right).
$$
The first five lower bounds (ranks 8,10,12,14,16) are **10,46,210,912,3810**. Sharpness beyond rank eight is not claimed.

## The fixed degree-six moment tensor

Write (y_i=x_{2i-1}x_{2i}) as Boolean monomials and (Q=\sum_i y_i) as an integer polynomial. The character lattice has a basis of products of ((1-\chi_j)); equivalently the multilinear coefficient of degree d in f is divisible by (2^d). Hence `u≡Q+2h mod 4` with h a Boolean polynomial of degree ≤3. On the zero set of q, Q is even and `Q/2 mod 2 = Σ_{i<j} y_i y_j`. Thus the mod-4 spill is the binary function
`g=(1+q)(Σ_{i<j}y_i y_j+h)`.
It has degree at most six, and its degree-six part is **fixed**: (\sum_{i<j<k}y_i y_j y_k), because every triple has three contributions, hence coefficient one. All dependence on the chosen integral lift is in lower degree.

Put d=m−3 and let S be the support of g. Make a binary matrix indexed by all d-subsets I,J of the 2m coordinates, with entry `Σ_(x∈S) x_I x_J`. A sum of a Boolean monomial over the whole cube is zero unless it uses every coordinate. Consequently the entry is one exactly when I and J are disjoint and their complement is three complete coordinate pairs. This is an exact Gram matrix of the d-monomial evaluations on S, not a bound using just the first two scalar moments.

For m≥4, |S| is even and every monomial evaluation row has even weight: the degrees of g and (g x_I) are strictly below 2m. On the even-weight subspace of (mathbb F_2^S), the dot product has the all-ones radical. Therefore the Gram matrix rank is at most (|S|-2). This accounts for the additive two, rather than just the number of independent monomials.

## Computing that rank by pairing the coordinates

In a row I, let s pairs be split (one coordinate selected), and k pairs be full, so s+2k=d. A potentially nonzero column must have opposite selections at exactly those same split pairs. Its k full pairs must be disjoint from the row's full pairs, among the remaining (2k+3) pairs. For each fixed split set and orientation the nonzero block is thus the disjointness matrix on k-subsets of a (2k+3)-set. Different orientations are paired by a block permutation, so their ranks add across the (2^s\binom{m}{s}) blocks.

Complement the column subsets and apply [Wilson's integral diagonal form for subset inclusion](https://www.sciencedirect.com/science/article/pii/S0195669813800467): the relevant entries are (inom{2k+3-k-i}{k-i}=inom{k+3-i}{3}) with multiplicity (inom{2k+3}{i}-inom{2k+3}{i-1}). They are odd exactly when (k-i≡0\pmod4), by Lucas. This proves the stated exact Gram rank and lower bound. It uses the incidence of whole pairs, not an assumption that different rank-six slices can choose disjoint repair budgets.

## An exact rank-eight witness

For compactness use two elliptic four-dimensional charts. Let
`q_E(x₁,x₂,x₃,x₄)=x₁x₂+x₃x₄+x₁+x₂`
and set (q'(x,y)=q_E(x)+q_E(y)). It is the split form (q) up to an invertible linear change: the two anisotropic planes from the linear terms have split direct sum, and the other two planes are already split. Explicitly, if (e_1,e_2) and (f_1,f_2) are the two anisotropic pairs, split pairs are ((e_1+f_1,e_2+f_1)) and ((e_1+e_2+f_2,e_1+e_2+f_1+f_2)). Linear changes preserve the sign-character lattice and support sizes.

The following is an explicit u modulo 64, in binary input order, two hex digits per entry. Its spills are exactly the five nonzero isotropic points in each elliptic chart with the other chart zero. Every Walsh sum is a multiple of 64, so (4u) is an integral virtual sign character. All ten spills already occur modulo four, and no other values change outside the leading support.

```js
const s="002f0f170e2f173f2623231b130626262d0000000b0000000f0000000017170f330000003d00000015000000000d01110f00000001000000010000000011050d1e13233b00072f17003303033f000000270000001500000001000000003d3505390000000300000013000000000f330305000000270000002f00000000232f072a2d312900291d0d002d0111090000001d000000270000001b000000002723132f0000003d000000150000000019010127000000250000001d000000000101012b0000003d0000003100000000090d3d2e1317270033373f003f03033f0000000201010100010101000101010100000002010101000101010001010101000000";
const d=Array.from({length:256},(_,i)=>parseInt(s.slice(2*i,2*i+2),16));
const E=x=>((x&1)*((x>>1)&1))^(((x>>2)&1)*((x>>3)&1))^(x&1)^((x>>1)&1);
const q=x=>E(x&15)^E(x>>4);
const parity=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const spill=d.flatMap((v,x)=>!q(x)&&v?[x]:[]);
if(s.length!==512||d[0]||d.some((v,x)=>v%2!==q(x))||
   spill.join()!=="4,8,13,14,15,64,128,208,224,240"||
   spill.some(x=>d[x]%4!==2))throw Error("wrong support");
for(let a=0;a<256;a++)if(d.reduce((z,v,x)=>z+v*(-1)**parity(a&x),0)%64)
 throw Error("nonintegral lift");
```

This is a finite scalar character-lattice obstruction. The moment test says which higher-digit support is forced; it does not identify the scalar model with the released projective construction.
