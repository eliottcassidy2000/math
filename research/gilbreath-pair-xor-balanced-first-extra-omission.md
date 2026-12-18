# One extra omission at the first balanced boundary

The [even high-noise interval](https://github.com/eliottcassidy2000/math/blob/102cce1ca23517c739cfdec789a22d90f6f123ae/research/gilbreath-pair-xor-even-high-noise-sharp-omission-interval.md) omits exactly st/2 pairs for two shores of even size s and deficit t≤s−2 from maximum cut distance. At the very next rung, **t=s−1**, the optimum is instead **s(s−1)/2+1 omissions** for every positive even s. In particular width 11 needs exactly **21** pair reads (not 22) to correct four wrong answers: s=4 and required cut distance is 9.

## Bound
Keep the notation of the high-noise proof: α,β are the maximum omission degrees. If α+β≤t, the sum of omission degrees is at most st. If α+β=t+1, the maximum-degree sets have to be completely joined across the shores. There are at most β and α such vertices, so the sum of degrees is at most s(t−1)+t+1=st. If α+β=t+2, each shore has at most β or α vertices within one of its maximum degree (they must be adjacent to an opposite maximizing vertex). Above baseline α−2 or β−2, each contributes at most two. Thus the sum is at most s(t−2)+2(t+2)=st+2. No larger α+β is compatible with a mixed two-site cut.

## Attainment and why cross edges are essential
Write s=2u. Omit K_(u+1,u) across the shores, and put a clique on the vertices left over on each shore (sizes u−1,u). The omitted high degrees on opposite shores add to s+1 but are always adjacent, so a mixed two-site cut loses at most s−1. Low degrees are two below the corresponding high degrees when any low vertices exist. The omitted graph has u(u+1)+binom(u−1,2)+binom(u,2)=s(s−1)/2+1 edges.

For a relevant cut whose smaller side has size q≥4, the retained size is at least q(2s−q−u−1), using maximum omission degree u+1. For s≥8, concavity in q says the minimum on [4,s] is at an endpoint; there its values are 6s−20 and s²/2−s. Both are at least the required 3s−3. (The second is in fact sufficient already for s≥8.) For s=2 only mixed pairs occur, and the finite cases s=4,6 give minimum 9,15 by the replay below. Omitting cross edges is essential to beat the old count: without them α+β≤t.

```js
for (const s of [2,4,6]) {
  const u=s/2, H=[];
  for(let i=0;i<s;i++)for(let j=i+1;j<s;j++){
    if(i>=u+1)H.push([i,j]);
    if(i>=u)H.push([s+i,s+j]);
  }
  for(let i=0;i<u+1;i++)for(let j=0;j<u;j++)H.push([i,s+j]);
  const pop=n=>{let c=0;for(;n;n&=n-1)c++;return c};
  let m=Infinity;
  for(let S=0;S<1<<(2*s-1);S++){
    const a=pop(S&((1<<s)-1)),b=pop(S>>s);
    if(a%2&&b%2) m=Math.min(m,(a+b)*(2*s-a-b)-H.filter(([i,j])=>((S>>i)^(S>>j))&1).length);
  }
  if(m!==3*s-3 || H.length!==s*(s-1)/2+1)throw Error(s);
}
```
