# The 1155 wheel refines the short-span odd three-loss class

Use the [certified plateau and 105-wheel result](gilbreath-three-loss-combined-105-wheel-single-residue.md). On the certified support of the hypothesized odd first-failure route every gap is 2(1+Ht) with t≥0, the prime labels exceed 37, L=345744867380 consecutive gaps are available and H≥345744867421. Below the prior fence it suffices to consider H≡−2 mod 105. Add the prime 11, keeping all unit vertices modulo 1155 and all nonnegative quotient steps. The ten remaining lifts, other than H≡−2 mod 1155, have mean cost at least 48/61 on every closed walk, sharp collectively. The comparison includes H≡0 mod 11, without assuming H is a unit modulo 1155.

More directly the potential certificate has range at most 1217. Every length-L path in any of those ten lifts therefore pays at least ceil((48L−1217)/61), including all ends. This gives actual span at least **188127758676421320689816**. Combining with the prior fence (which was higher outside −2 mod 105), any hypothetical route whose upper prime is below this new bound must have H≡−2 mod 1155. This is a refinement of the residue cut below the stated bound, not an exclusion of the remaining class or a general Gilbreath verification. The remaining class still admits the 0,1 wheel alternation at vertices −1 and 1.

## Portable certificate

For quotient t, an edge x→y is admitted when y=x+2(1+Ht) modulo W and both vertices are units. Give it reweighted cost 61t−48. Relax the short steps t<24; the code verifies a potential for every such edge with range at most 1217. For every t≥24 the reweighted cost is already at least 1416, so the same potential satisfies those edges automatically. Telescoping the potential over the actual prime path provides the finite endpoint correction. A wheel-only closed walk certifies sharpness at H=103. It has 183 steps totaling 144, and need not represent actual primes.

```js
const W=1155, U=Array.from({length:W},(_,x)=>x).filter(x=>x%3&&x%5&&x%7&&x%11);
const ok=Array.from({length:W},(_,x)=>U.includes(x));
for(let H=103;H<W;H+=105){
  if(H===W-2) continue;
  const E=U.flatMap(x=>Array.from({length:24},(_,t)=>[x,(x+2*(1+H*t))%W,t]).filter(([,y])=>ok[y]));
  const a=new Int32Array(W);
  for(let i=0;i<U.length;i++){
    let changed=false;
    for(const [x,y,t] of E) if(a[y]>a[x]+61*t-48){
      a[y]=a[x]+61*t-48; changed=true;
    }
    if(!changed) break;
  }
  if(E.some(([x,y,t])=>a[y]>a[x]+61*t-48)) throw Error("edge");
  if(Math.max(...a)-Math.min(...a)>1217 || 61*24-48<1217) throw Error("range");
}
const [start,...steps]=[943,1,0,1,0,1,5,6,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,2,2,0,1,3,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,2,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,0,1,0,1,0,1,0,1,3,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,3,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,0,1,0,1,0,1,0,1,3,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,2,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,3,2,1,0,1,2,2,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,2,3,4,0,2];
let x=start,c=0;
for(const t of steps){x=(x+2*(1+103*t))%W;c+=t;if(!ok[x])throw Error("cycle");}
if(x!==start || 61*c!==48*steps.length) throw Error("mean");
const L=345744867380n,H=345744867421n;
if(2n*L+2n*H*((48n*L-1217n+60n)/61n)!==188127758676421320689816n)throw Error("span");
```
