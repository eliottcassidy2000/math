# The fourth-moment aliases in the rank-four folded Smith family

[Lagrange’s first-overlap proof](https://github.com/eliottcassidy2000/math/blob/90272413e90e08a047d0dd99367f12c5e0be8830/research/folded-smith-four-moments-ranks-four-five-beyond-two-periods.md) gives the first rank-four and rank-five widths. His [residue-matching argument](https://github.com/eliottcassidy2000/math/blob/6be868e3e6c84522ae8af346d034fd2fe0e6ccbb/research/folded-smith-four-moments-beyond-two-periods.md) also identifies the one-parameter rank-four form below width 3P. Here is the exact new observable on that family: its signed fourth-moment aliases are Eisenstein norm representations. The signed sixth moment, centered at the marked support midpoint, separates every such alias.

## The family by a disjoint-overlap proof

Assume P≥6 is the full period and rank four is below the CRT box rank. A nonzero signed difference D with equal folds and raw moments 0–3 has D=(x^P−1)Q, with Q matching moments 0–2. Normalize the left endpoint to zero and assume width(D)<3P, so width(Q)<2P. If Q has positive and negative mass T on each side, Newton gives T≥3; overlap pairs (i,i+P) are disjoint, and each sign can save at most floor(T/2) from mass 2T. Rank four requires T≤4. If T=4, both signs pay the full two units. Every coefficient of Q must then sit in a same-sign equal-magnitude pair, so Q=(1+x^P)R and the two sides of R have mass two and equal moments 0–2. Newton again forces R=0. Hence T=3, and each sign pays exactly once.

Choose sign so the two paid pairs start at 0 and d>0. This is possible after translation: the smaller starting site is the support minimum because the two third entries determined from the moments lie in [0,P+d]. In detail, before translating, use the starts s<t of the paid pairs, take d=t−s, and subtract s from all exponents. Equal sums and squares of (0,P,a) and (d,P+d,b) give a=(P+3d)/2, b=(P−d)/2. The starting sites of all overlap pairs differ by less than P. Thus 0<d<P, d≡P (mod 2), and the displayed a,b are in the required interval. Conversely these two triples have no cross-sign coincidences, save one same-sign overlap per side and give width 2P+d. At P=3d a third entry duplicates an endpoint on its own side in Q; it is not an exception. This classifies reduced rank-four differences, up to translation and sign, in the stated width range. Reflection brings back the same D, not a second shape.

## Two different shapes can have the same signed fourth moment

Use the orientation with Q positive on (0,P,(P+3d)/2). Put c=P+d/2, the midpoint of D’s support, and M_j=Σ a_x(x−c)^j for D(X)=Σ a_x X^x. Centered generating function:
```
Σ a_x e^((x−c)t)
  = 4 sinh(Pt/2) [sinh((P−d)t/2)+sinh(dt)−sinh((P+d)t/2)].
M_4 = −6 P d (P²−d²).
M_6 / M_4 = (15/8)(P²+d²).
```
The expansion is even. For the ratio, set v=(P−d)/2 and use (v⁵+d⁵−(v+d)⁵)/(v³+d³−(v+d)³)=(5/3)(v²+vd+d²) before multiplying by the outer sinh. Translation does not change the raw fourth moment because moments 0–3 vanish. Two distinct positive d,e give the same fourth moment iff d²+de+e²=P², the norm of d−eω for ω²+ω+1=0. This compares two *differences*, not equal moments of the four spectra separately. At most two admissible positive parameters can share a fourth value, since d(P²−d²) first rises, then falls.

The first example in this range is P=7, d=3, e=5: M₄=−5040 for both, and M₆=−548100 versus −699300. The same mechanism occurs at the actual P=210 bank, with d=90,150 and widths 510,570, both M₄=−4082400000. To parameterize the positive norm solutions write t=e/(P−d) and draw the line through (1,0) on x²+xy+y²=1. Then d/P=(t²−1)/(t²−t+1), e/P=t(2−t)/(t²−t+1), with 1<t<2 and the integer and parity conditions retained when clearing denominators. This is an exact 60-degree version of the rational-conic construction for Pythagorean triples, not an equivalence of their integral trees. The sixth-to-fourth ratio recovers d at a known P. If the support midpoint isn’t marked, it is raw M₅/(5 M₄): the centered fifth vanishes and lower terms vanish.

## Replay

Exact integer replay over all P=6,…,160 and all 6,316 admissible (P,d) confirmed rank four, the lower vanishing, and both displayed moment formulas. A minimal standalone replay, using doubled centered coordinates to handle odd d:
```js
for (let P=6; P<=160; P++) for (let d=1; d<P; d++) {
  if ((P-d)%2) continue;
  const q = [[0,1],[P,1],[(P+3*d)/2,1],[d,-1],[P+d,-1],[(P-d)/2,-1]];
  const D=new Map();
  for (const [i,a] of q) for (const [j,b] of [[i+P,a],[i,-a]])
    D.set(j,(D.get(j)??0)+b);
  const M=k => [...D].reduce((s,[x,a])=>s+BigInt(a)*BigInt(2*x-2*P-d)**BigInt(k),0n);
  const m4=M(4)/16n, m6=M(6)/64n;
  if ([0,1,2,3,5].some(k=>M(k)!==0n)
      || [...D.values()].reduce((s,a)=>s+Math.max(0,a),0)!==4
      || m4!==-6n*BigInt(P*d*(P*P-d*d))
      || 8n*m6!==15n*BigInt(P*P+d*d)*m4) throw Error([P,d]);
}
```
This is a fault-free numerical fold model, not a description of actual Witt transport or an additional proof of the first-width rank-five result.
