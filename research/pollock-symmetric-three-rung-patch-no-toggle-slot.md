# A symmetric three-rung patch fills the last Pollock ladder holes with no extra slot

**Theorem.** Under the actual seed and growth hypotheses of the [cubic rescaling ladder](https://github.com/eliottcassidy2000/math/commit/bf6cc4b91258fc076d301385b43de114b3069666), every sufficiently large integer has a ladder representation with distinct positive indices, **without the additional toggle slot**. This applies to each of the five rationally centered figurate cubics (separately, given its seed). The slot count still grows as `log log N / log(3/2)+O(1)`; the improvement removes one explicit slot from the same ladder, not the growing count. Total index remains O(N^(1/3)).

The [fixed two-translate argument](https://github.com/eliottcassidy2000/math/commit/2958abd007fe94836f189c043b177724326ec7fb) paid a spare slot, and the [distinct-index version](https://github.com/eliottcassidy2000/math/commit/1c8731a5e1a697edda11ca5a928f0d9987f75cbd) reserved two indices to avoid collisions. Instead, replace the *three existing* end selectors by a symmetric pair and the original last selector. This is the fixed-second-moment pairing idea run backwards: the pair now keeps its first moment and adjusts its second moment in named square increments.

## Exact endpoint law

Use inclusive intervals I_j=[C_j,B_j] of length L_j, cap H_j, polynomial F(x)=Ax^3+Bx+C on x in rho+Z, A>0, and q(x)=F(x+1)−F(x). Let G_j=F(H_j+1)−L_j be the full gap after B_j. Endpoints satisfy B_j=B_(j−1)+F(H_j), and `G_j=q(H_j)+G_(j−1)`. For j≥3 put H=H_j, h=H_(j−1), g=H_(j−2), f=H_(j−3), and delta_j=q(H_j)−L_(j−1)>0. Then **G_j=F(h+1)+delta_j** by substituting L_(j−1)=F(h)−G_(j−2).

For an integer u≥1 put
```text
P_j(u) = I_(j−3) + F(h+1−u) + F(h+1+u) + F(H).
```
This uses the existing stage-j budget. The right endpoint of P_j(u) is B_j+G_j+epsilon, with the exact formula
```text
epsilon = 6 A (h+1) u² − delta_j − G_(j−3) + delta_(j−1).
```
Indeed subtract B_(j−3)+F(g)+F(h)+F(H), expand the symmetric pair, then use q(h)=F(g)−G_(j−3)+delta_(j−1). Note that centered indices h+1±u stay in the same affine lattice; this operation needs no multiplication of that lattice.

Choose the least integer u≥1 making epsilon nonnegative. The established growth estimates for the ladder give H of order h^(3/2), G_(j−3)=O(q(f))=o(h), and delta_j=O(H). Thus u=O(1+sqrt(H/h)), and overshoot epsilon=O(h+sqrt(hH))=O(h^(5/4)). On the other hand L_(j−3) is of order q(g), hence of order h^(4/3). These powers are different: **the overshoot is o(L_(j−3))**. The new indices all exceed f, are positive and distinct, and are at most H; the two middle indices are h+o(h), whereas f=o(h) and h=o(H). The interval P_j(u) consequently covers the last L_(j−3)−epsilon integers up to B_j+G_j=C_(j+1)−1. This length tends to infinity.

Now use the previously proved clipped rescaling/transport repair: beyond its initial stage, all leftover holes in the j-th gap lie in C_(j+1)+E, with the **same finite offset set E**. The new terminal interval covers all of them eventually. That takes no extra slots and needs no reserve indices. The rest of the earlier proof, including distinctness and the O(H) stage index cost, is unchanged.

## Exact replay on the illustrative octahedral seed

```js
const O=n=>(2n*n*n*n+n)/3n, q=n=>2n*n*n+2n*n+1n;
function cap(L) {
  let a=0n,b=1n; while(q(b)<=L)b*=2n;
  while(b-a>1n){const t=(a+b)/2n;if(q(t)<=L)a=t;else b=t}
  return a+1n
}
let L=[444n],H=[8n];
for(let j=1;j<=10;j++) {
  const z=cap(L.at(-1)),h=H.at(-1);
  H.push(z);L.push(L.at(-1)+O(z)-O(h+1n));
  if(j<3)continue;
  const g=H[j-2],f=H[j-3],G=O(z+1n)-L[j],delta=q(z)-L[j-1];
  const D=u=>O(h+1n-u)+O(h+1n+u)-O(g)-O(h);
  let u=1n;while(D(u)<G)u++;
  const e=D(u)-G;
  if(e!==q(h)-O(g)-delta+4n*(h+1n)*u*u)throw Error("endpoint");
  if(h+1n-u<=f||h+1n+u>=z||e>=L[j-3])throw Error("fit");
  if(j===6 && (u!==6n||e!==20293n||L[j-3]-e!==816780n))
    throw Error("marked example");
}
```

The structural analogy is precise: the earlier [marked frame](https://github.com/eliottcassidy2000/math/commit/938d6e7f420afaf8b072d0ab77801532c83df73b) kept one set of anchors and paid only the new chords; here the old cap and the two last endpoint frames stay pinned, and a single square increment pays the final seam. The `h^(5/4)` mesh versus `h^(4/3)` interval is what creates actual overlap, rather than a formal endpoint identity alone.
