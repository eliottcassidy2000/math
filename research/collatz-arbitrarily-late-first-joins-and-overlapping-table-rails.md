# Arbitrarily late first joins beyond the three-odd boundary

This extends the [two-way delay class](https://github.com/eliottcassidy2000/math/blob/794889c5d7d584ec3b41306689ab6b4360156392/research/collatz-reverse-receipt-haar-aperture-and-two-way-delay.md), the [first-hit prefix lattice](https://github.com/eliottcassidy2000/math/blob/d8020a23103c1d3806f9a5e464e3b94882da1d08/research/collatz-first-pooled-exit-prefix-lattice.md), and the [finite lateral compiler](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md).

**Theorem.** For every j≥0, r≥3 and J≥1, there is an explicit infinite progression of positive odd seeds n with the following properties:
1. The anchor follows j fast pairs 110, then r odd-to-odd steps of valuation one. Its first run of three odd shortcuts wins the race against a first coefficient crossing, however large j is.
2. No smaller positive odd predecessor reaches n within J odd-to-odd steps.
3. A second route from a strictly smaller odd seed first joins the anchor's path at the endpoint of those r steps after the fast pairs. The meeting can be arbitrarily late. A finite initial segment of the progression may be discarded.

In particular an eligible crossing before three odds is not forced on every seed. But losing that first-hit race need not lose the certificate: the two routes can be kept separate all the way to a later, verified meeting.

## Constructing the incoming leg in the same frame

Let F be 110 under the shortcut map, F(x)+5=9(x+5)/8, and take w=F^j(n). On the valuation-one part the odd map sends x+1 to 3(x+1)/2. Put y=(3/2)^r(w+1)−1. Require n≡−1 mod 2 only as an oddness condition; the exact dyadic guard will be n=−5+8^j t with 9^j t≡4 mod 2^(r+1). This makes all j fast pairs legal and w≡−1 mod 2^(r+1). The required ternary guard on n is n≡1 mod 3^J, ensuring no shorter incoming receipt by comparison at target 1: any word legal at n through that depth is also legal at 1, has a positive integral source there, and hence has slope greater than one.

Enter y not by the valuation-one predecessor used by the anchor, but by a single inverse step with exponent

    a=1+2·3^(r−1)u,    γ=(2^a−2)/3^r,    u≥1.

Its preceding odd value z satisfies

    z+1=3^(r−1) [2^(a−r)(w+1)−γ].

Then apply r−1+d inverse valuation-one steps, giving the alternate source

    m+1=(2^(r−1+d)/3^d)[2^(a−r)(w+1)−γ].

All these steps are legal if w+1≡γ·2^(r−a) mod 3^d. The mark γ·2^(r−a) is

    2^r (1−4^(−3^(r−1)u))/3^r   in Z_3.

For distinct u values, the 3-adic valuation of the difference of marks equals v_3 of their difference, by the lifting identity v_3(4^k−1)=1+v_3(k). Thus u selects any prescribed mark modulo 3^(2j+J), one residue class at a time. Choose the mark congruent to

    −4 + 6(9/8)^j  (mod 3^(2j+J)),

then choose a positive lift u large enough that a−1>j. This prescribed mark is the value of w+1 at the rational ternary lift n=1. Choose d≥2j+J strictly large enough that

    (9/8)^j · 2^(a−1) · (2/3)^d < 1.

The condition on w+1 modulo 3^d is now solvable: after dividing by 3^(2j), it prescribes one residue of n modulo 3^(d−2j), and retains n≡1 mod 3^J. CRT joins it to the dyadic guard at n. The slope of m as a function of n is the strict contraction displayed above, so for all sufficiently large members of the progression the full second leg is positive and m<n. Its terminal edge into y has exponent a, different from the anchor's last exponent 1.

There are no earlier meetings on the odd-entry diagrams after excluding finitely many initial seeds. In every earlier anchor cell, including the intermediate odd entry of each fast pair, the affine slope has form 3^v/2^h with v−h≤0. In the alternate valuation-one chain, every affine slope has v−h=a−1−j>0: steps of valuation one add one to both exponents. Thus no equality between two such named cells is an identity in n. There are finitely many comparisons, each with at most one exception. Ordinary shortcut or unaccelerated paths also cannot merge earlier without sharing the next odd entry; the last even stretch immediately before y can overlap. So “first join at y” refers to the **odd-entry graph**, or to its last incoming bundles when expanded as full tables. Every fast prefix nominal multiplier is ≥1, and the r subsequent valuation-one steps rise, proving the first-hit comparison.

## Small instance

Take n=64,775,599 and m=56,803,327. The first three odd landings from n are 97,163,399, 145,745,099 and 218,617,649; from m the alternate route reaches that last value after 17 odd steps, with no earlier common odd entry. The inverse exponent word is (7,1,2,2) followed by thirteen ones. This example lies in n≡1 mod 3. With lifts n+76,527,504 t and m+67,108,864 t the common endpoint increases by 258,280,326 t and both words stay legal for t≥0. The theorem above is not limited to this short example or to a fixed J.

```js
function odd(x,v){const out=[x];for(let i=0;i<v;i++){
 x=3n*x+1n;while(x%2n===0n)x/=2n;out.push(x);
}return out;}
const A=odd(64775599n,3),B=odd(56803327n,17);
if(B.at(-1)!==218617649n||A.filter(x=>B.includes(x)).join()!=='218617649')throw Error("join");
```

## Table chart: literal overlap and reconstructed overlap

Use distinct outgoing table labels M_+(n)=4n+1 and M_−(n)=4n−1 on the two unaccelerated positive rails, and reserve modulus one as the zero chart. The − rail gives 1→2, 2→1, 3→8, 4→2 and outgoing labels 3,7,11,15 at those four vertices. On the + rail the 1→4→2→1 cycle has primary labels 5,17,9; its reflected labels are 3,15,7. If those are made the primary + labels, the congruence-class assignment to rails has to be swapped, or tables must be marked as reflected instead of reused as primary labels. Lateral certificates are always two incoming routes to one vertex, never a second out-edge.

For consecutive labels A,B on either primary rail, an odd step gives B−3A=±2 and an even step gives 2B−A=±1. Hence gcd(A,B)=1: adjacent tables have no common nontrivial cyclic quotient. There is nevertheless a sharp geometric overlap. At identical nonnegative row and column coordinates 0≤i,k<N=min(A,B), the entries agree **iff ik<N**. Indeed both represent ik mod their respective moduli; if equal they give a common residue below N. The product is <AB, so CRT forces equality with the actual product. The literal shared cells are exactly the divisor Ferrers region, of size

    2N−1 + Σ_(u=1)^(N−1) ⌊(N−1)/u⌋.

Outside that region one should not identify the two entries. Keep their pair: CRT reconstructs the integer product everywhere on the common coordinate square, with transpose symmetry intact. This is a precise overlap rule across independently sized physical tables. The analogous valuation address above preserves the marks of both route bundles at a join.

Archive transfers: the [guarded Ferrers/Zeckendorf middle digit](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates retaining the level of the ternary guard; the [Bott doubling clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivates using the isometric exponent register; the [Young first-hit boundary](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-cap-two-first-hit-phase-transfer.md) distinguishes crossing first from recovering a certificate afterward. Additional independent archive draws: [Galois ramification clusters](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) distinguish the coarse partition from precision within a branch, and [quartic trace readout](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) motivates recovering the integer from joint modular data rather than equating residues.
