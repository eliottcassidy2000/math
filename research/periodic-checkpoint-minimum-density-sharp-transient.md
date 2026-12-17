# Sharp transient before the sparsest periodic checkpoint trace controls every wait

The [quartic waiting-time law](https://github.com/eliottcassidy2000/math/blob/67d5d959725a15bcfbc72460f46ee559d88a21cf/research/fermat-quartic-alias-all-exception-wait-law.md) shows that, for that wheel, the worst residual wait comes from an intercept with the minimum number of stops per period. For general periodic guard computations that fails at short waits, but there is a sharp universal transient independent of the period length.

Let a nonempty family of binary traces share a period P. The sparsest traces have m≥1 stops per period. Write W_s for the largest over traces of the shortest length guaranteeing s stops in every interval; write H_s for the same maximum only over m-stop traces. Thus H_0=0 and H_(qm+r)=qP+H_r for 0≤r<m.

**Universal law.** If q≥r, denser traces cannot beat H_(qm+r); in particular W_s=H_s for all s≥m(m−1). This threshold is sharp for every m≥2 and every P≥m(m+1). For 1≤r<m and q<r, the exact largest possible excess W_(qm+r)−H_(qm+r), over all families with parameters P,m, is

    max(0, P−m−1+r−q−ceil(rP/m)).

For m=P there are no denser traces and the excess is zero, also given by the formula.

## Proof

For a trace with h stops, the guarantee for s stops is the largest sum of s consecutive positive cyclic gaps. An interval beginning just after the left endpoint must extend to the final stop, and an interval starting later does not wait longer. Any h successive gaps sum to P. If q≥r and h≥m+1 then qm+r≤qh, so the denser trace has s-gap lengths at most qP. A sparse trace has s-gap lengths at least qP.

For q<r and a denser trace, remove stops until only m+1 remain; removing stops cannot lower the guarantee. For h=m+1, s=q(m+1)+(r−q). After q periods the remaining r−q gaps have total at most P−(m+1−(r−q)), because each unused gap is at least one. Attain this with all but one gap equal to one. On each sparse trace the largest r-gap sum is at least ceil(rP/m), its rounded-up mean. This is attained simultaneously at all r by placing the sparse stops at floor(iP/m), 0≤i<m: an r-step increment is a floor or a ceiling of rP/m. Thus the two-trace family (balanced sparse, clustered dense) achieves the displayed maximum for every q,r. At q=m−2,r=m−1 the excess is floor(P/m)−m>0 if P≥m(m+1). This gives a failure at s=m(m−1)−1.

For example P=12 and m=3: gap lists (4,4,4) and (9,1,1,1) give W_2=10 rather than 8, and W_5=21 rather than 20. From s=6 on, the sparsest trace always controls the wait. The original quartic wheel's immediate law comes from its extra residual witness property; it is not a consequence of the minimum stop count alone. Neither comparison asserts that the traces arise from consecutive primes.

## Small exhaustive replay

```js
function* compositions(P,h) {
 if(h===1){yield [P];return;}
 for(let t=1;t<=P-h+1;t++)for(const v of compositions(P-t,h-1))yield [t,...v];
}
function gap(g,s) {
 const h=g.length,P=g.reduce((a,b)=>a+b);
 return Math.floor(s/h)*P+Math.max(...g.map((_,i)=>
    Array.from({length:s%h},(_,j)=>g[(i+j)%h]).reduce((a,b)=>a+b,0)));
}
for(let P=3;P<=12;P++)for(let m=2;m<P;m++){
 const sparse=[...compositions(P,m)];
 const dense=Array.from({length:P-m},(_,i)=>[...compositions(P,m+1+i)]).flat();
 for(let r=1;r<m;r++)for(let q=0;q<=m;q++){
  const a=Math.min(...sparse.map(g=>gap(g,q*m+r)));
  const b=Math.max(...dense.map(g=>gap(g,q*m+r)));
  const target=q>=r?0:Math.max(0,P-m-1+r-q-Math.ceil(r*P/m));
  if(Math.max(0,b-a)!==target)throw Error([P,m,q,r,a,b,target]);
 }
}
```
