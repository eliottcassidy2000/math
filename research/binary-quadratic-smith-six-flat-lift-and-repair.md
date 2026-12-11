# Quadratic Smith residues: the six-flat lift obstruction and its exact repair cost

**Proved:** classification when the lift is confined to the residue's own support, and a sharp repair law for six-bit quadrics tensored with free coordinates. A larger bank may restore a lift. This is for binary hyperplane reads; it is not an odd-prime tetrahedral assertion.

Use [Erdős's quadratic carry](https://github.com/eliottcassidy2000/math/blob/d1366b8cffbbdf2ef59e275ae642e40ceefe1d5c/05-knowledge/results/binary_affine_read_smith_quadratic_carry_obstruction_erdos_20261211.md) and his integral Walsh formulation. In rank \(r\ge3\), a quadratic binary word \(h\) in the third top residue layer lifts if there is an integer vector \(w\), supported in the available frequency bank \(\Omega\), with \(w\bmod2=h\) and all unnormalized Walsh sums divisible by \(2^{r-2}\). In that situation the inverse Walsh sum divided by \(2^{r-2}\) gives an integer physical function, and a nonzero-frequency odd entry gives order \(2^{r-3}\) when \(r\ge4\). Zero frequency is always available in the actual read bank. Here we distinguish the stricter question: does a lift exist **without any even entry outside the support of \(h\)**? For the full affine incidence Smith problem see [Chandler, Sin and Xiang](https://arxiv.org/abs/math/0312506).

**Theorem.** Such a lift exists exactly when the alternating polar form of \(h\) has rank at most four. If the polar rank is at least six, any repair by extra frequencies outside \(\{h=1\}\) needs at least \(2^{r-6}\) extra points. This bound is attained exactly for rank six with \(h\) constant on cosets of the polar radical. In that case any one complementary radical coset is a minimum repair.

## Restriction and both six-dimensional carries

Affine changes of the dual coordinates preserve Walsh divisibility (they permute and sign the Walsh entries). On restricting \(w\) to an affine \(k\)-flat, \(k\ge2\), average the Walsh sums over its \(2^{r-k}\) annihilator characters with the sign of the affine translate. The result is the restricted Walsh sum and is divisible by \(2^{k-2}\). Conversely tensoring with the constant-one vector on \(s\) free coordinates multiplies the nonzero Walsh entries by \(2^s\).

A nondegenerate restriction to a six-flat is affinely \(h=c+q\), \(q=x_1x_2+x_3x_4+x_5x_6\) over \(\mathbb F_2\); a translation removes the linear part. Write \(Q\) for the same sum over the integers on Boolean points. Walsh divisibility by 16 implies all second moments are zero modulo 4, since \(\sum w\,x_i x_j\) is a signed combination of four Walsh sums divided by 4. Constant mass is zero modulo 16.

* If the support is \(q=0\), \(\sum w Q\equiv2\pmod4\), because the nine points with \(Q=2\) carry odd weights.
* If the support is \(q=1\), use \(\sum w(Q-1)\equiv2\pmod4\): the unique point with \(Q=3\) carries an odd weight.

So **both** sides are hostile on their own support. This reconciles, rather than contradicts, Erdős's complementary incidence replay: that bank includes the extra zero frequency, which is outside \(\{q=1\}\). Its coefficient is necessarily \(2\bmod4\) for the residue \(q\). On the zero side, any single complementary repair point also needs coefficient \(2\bmod4\), by the first of the two mod-four obstructions above. Explicit lifts with that coefficient are given below.

Any quadratic with polar rank at least six has a nondegenerate six-flat. Restriction proves nonexistence with no repair. More strongly, *every* nondegenerate affine six-flat needs at least one repair point. Averaging over translates of a fixed nondegenerate six-space gives the lower bound \(2^{r-6}\). If equality holds, **every** such flat contains exactly one repair point, by the same average for every direction. Any vector outside the radical lies in a nondegenerate six-space: pair it with a vector with polar pairing one, and split off two more symplectic planes. Thus two repair points cannot differ outside the radical. The repair set lies in one radical coset of size \(2^{r-\operatorname{rank}B_h}\). Equality forces rank six and that entire coset, hence \(h=0\) on it. If \(h\) varies along the radical there is no such coset.

For sufficiency at equality, a rank-six quadratic constant on its radical is the six-dimensional core tensored with free variables. On each level of the core \(q\), points \(a,b\) can be exchanged by a \(q\)-preserving affine map: put \(v=a+b\) and use \(x\mapsto x+(1+q(v)+B_q(x,v))v\). This is an involution, preserves \(q\), and sends \(a\) to \(b\), by the polarization identity. Thus the two explicit six-bit witnesses below give a one-point repair for **every** point on the missing side. Tensoring with ones on the free variables gives a lift on the desired coset. The count includes zero as a correction point when it is used, even though that frequency is free in the actual read bank.

## Rank four and below: constructive positive side

Split the polar form into \(m\le2\) symplectic pairs and a radical. Translation removes linear terms on those pairs. Up to free coordinates and affine transformations the word is \(c+\sum_{i=1}^m x_i y_i\), or \(z+\sum_{i=1}^m x_i y_i\) for one linear radical variable \(z\); in the second case absorb the constant into \(z\). Affine words lift by the indicator of an affine flat or the whole cube. For one symplectic pair the core divisibility is \(2^0\) in two coordinates; with a linear radical coordinate the graph has four points, so every Walsh sum is even, as required.

For two pairs without a radical term, the four-bit support has even size. Give its points weights \(\pm1\) to make the total zero. Walsh values differ from the total by minus twice a sum on a linear halfspace; such a sum is even, since the product of a quadratic by a linear form has degree at most three on four bits. All Walsh sums are therefore multiples of four. With a linear radical term, the five-bit support is \(z=1+x_1y_1+x_2y_2\). Give each point weight \((-1)^{x_1y_1}\). Each Walsh sum factors into a quadratic pair sum \(\pm2\) and a linear pair sum \(0\) or \(4\): the roles of the pairs swap with the character at \(z\). This gives divisibility by eight. Free coordinates tensor as above.

## Exact certificates

Order core points by their six-bit integer masks. In each witness the final entry belongs to the indicated repair point. The replay transports to every repair point by the affine involution and directly checks 4,096 Walsh sums, with no Smith elimination.

```js
(() => {
const par=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const q=a=>Number((a&3)===3)^Number((a&12)===12)^Number((a&48)===48);
const V=Array.from({length:64},(_,i)=>i);
const a=[11,5,5,3,1,1,3,3,3,3,3,1,1,1,3,3,1,1,1,1,3,3,3,1,1,1,1,1,1,1,3,1,1,1,1,1,2];
const b=[9,5,5,5,1,1,1,3,3,3,1,1,3,1,1,1,3,3,3,1,1,1,1,1,1,1,1,1,2];
let checks=0;
for(const [h,w,t] of [[x=>1-q(x),a,3],[q,b,0]]){
 const H=V.filter(h), S=[...H,t], canonical=new Int32Array(64);
 if(w.length!==S.length||h(t))throw Error("bad witness shape");
 S.forEach((x,i)=>canonical[x]=w[i]);
 for(const r of V.filter(x=>!h(x))){
  const v=r^t, B=x=>q(x^v)^q(x)^q(v);
  const ww=V.map(x=>canonical[x^((1^q(v)^B(x))?v:0)]);
  if(ww[r]!==2||V.some(x=>(ww[x]&1)!==h(x)||(!h(x)&&x!==r&&ww[x])))throw Error("wrong support");
  for(const x of V){
   if(ww.reduce((s,w,y)=>s+(par(x&y)?-w:w),0)%16)throw Error("bad Walsh sum");
   checks++;
  }
 }
}
if(checks!==4096)throw Error("wrong replay count");
return checks;
})()
```

## Three archive bridges and current parallel lanes

- [Quaternion marked-permutation obstruction](https://github.com/eliottcassidy2000/math/commit/76d17c46176d3fbe360baab9af3482c68ab3e968): label the actual defective witness. In the binary core, \(Q\) and \(Q-1\) are different forced witnesses, and the marked even coefficient is exactly \(2\bmod4\).
- [Finite blocker reach certificates](https://github.com/eliottcassidy2000/math/commit/0f27d604eb98341f3398f7e39be4514e221e0164): turn repair into a hitting condition. Here the family to hit is intrinsic, all affine six-flats with nondegenerate polar restriction; covering a single parallel class is necessary but can miss equality.
- [Tropical conflict-matroid compression](https://github.com/eliottcassidy2000/math/commit/e655fb8612b896acf7a333bf1c63ceefe7d15697): contract the null directions. Equality forces a single fibre of the quotient by the polar radical, and the core supplies a witness on every such complementary fibre.

The current ternary Gram results (common seam, unequal widths, network pushout, and four-direction circuit) concern simultaneous compatibility of local forms. The binary condition here instead asks whether each six-flat has a correction site; even coefficients at overlapping sites must still be solved jointly in general. The five-color mass-and-first-moment certificates suggest testing interval support of such witnesses rather than counting coordinates alone. The projective blocking quadric leaves no *rational* invisible direction; the binary quadric here is a frequency-bank support condition, not a denominator result for those line reads. The parallel eleven-mark wheel capacity and reserve-prime cutoff likewise address joint coverage, whereas its protected offsets are pointwise impossibilities.

Open: a sufficient repair criterion in polar rank eight and higher, or the exact third Smith layer for arbitrary enlarged binary banks.
