# The central-blind sign needs a late fourth-bit witness but a shallow first edit

Put the lone negative reference at (3P/4−1,0) or its reflection (3P/4−1,P/4), P=2^d≥16. For mixed paired experiments the exact maximum allowed **later** edit height needed for full rank is **P/2+1**, even with no restriction on the earlier mask. At that later depth the exact maximum allowed **earlier** height is **3**, or **4 if every earlier mask must have two sources**. Thus the two ends of the paired read have very different costs. The lower-digit [central-blind sign](https://github.com/eliottcassidy2000/math/blob/4d1e3ca8e8c082604d03936d3f862c49e98e83cd/research/gilbreath-boundary-sign-two-pool-and-top-bit-seams.md) and the unrestricted [fourth-bit result](https://github.com/eliottcassidy2000/math/blob/f65a2bda8cbea01afa85cc2fe5fe6d17ea5e4d34/research/gilbreath-arbitrary-single-negative-full-mixed-quotient-two-source.md) do not by themselves distinguish these costs.

Write H=P/2. An earlier invisible gate (u,i) yields its parity mask if bridged to an active later invisible gate (w,k): i−k must be a submask of w−u. In particular the interval of earlier sources is contained in [k,k+w], the interval of that later gate.

## Exact caps at the blind sign

**Later lower bound.** At the blind reference the only changes from the positive activity rule are deletion of the one-carry gates swapping the highest two bits. If w<H, an active later mask lies in a single half and avoids the two middle sources H−1,H, by the exact blind-seam description. Both endpoints of its interval are actual support points, so no earlier gate bridged to it can touch those middle sources either. At w=H every gate has odd unsigned count, so none is invisible. Hence later depth H is insufficient, independent of the earlier cutoff.

**Stock of earlier edges.** With earlier u=1 or 2 the unsigned-invisible two-source candidates on the whole interior form a tree: u=1 joins (1,2),(3,4),...,(P−3,P−2), while u=2 joins consecutive pairs alternately via (2,4),(3,5),(6,8),(7,9),.... At the blind reference this tree is missing exactly the middle edge {H−1,H} once later height H+1 is allowed.

To see the within-half edges exist, first consider the positive reference at any dyadic width M≥8. For an odd i, the u=1 pair (i,i+1) admits a later witness as follows. Reflect to i≤M/2−1. For i=1 take (w,k)=(5,1), whose count M−6 has valuation 1. Otherwise let s=v₂(i+1) and k=2^(s−1), and set w=1+i−k. Now i−k=w−1, so the bridge is valid. The unsigned carry comparison at that later gate adds k to M−2−i, which has exactly s trailing ones. This addition makes exactly one carry, at bit s−1. Also w>1 and k is an interior gate position. Thus every u=1 edge is present. Lift these witnesses by doubling heights and using even and odd indices to get the u=2 edges; at M=8 the two interior u=2 gates (2,2),(2,3) both bridge to the active later gate (3,2). In each half of a blind reference the relevant w<H masks are exactly these smaller positive masks, since no local gate swaps the top bit of the whole board. Their unsigned carries and bridge are unchanged by translating into the high half.

**Two middle sources and the join.** The one active later gate (H+1,1) witnesses both earlier g=(2,H−2) and g=(2,H−1), yielding {H−2,H} and {H−1,H+1}. Its unsigned count H−2 has valuation one. The blind mark cannot switch it off, because for the left reference the path-test difference v−w is even and k=1 is odd; reflection gives the other reference. The missing edge g=(1,H−1) can never be witnessed: for w≤H use the lower bound above; for w=H+s>H the Lucas bridge would require the low-bit complement H−1−k to be a submask of s−1, hence k≥H−s. But the gate row allows only k≤H−1−s, a contradiction.

The two components of the surviving u≤2 tree are the low half-interior with H adjoined, and the high half-interior with H−1 adjoined. Add g=(3,H−3), witnessed by the same (H+1,1): its four consecutive sites meet each component oddly. This proves earlier cap **3** and its optimality. If only edges are allowed use g=(4,H−2), also witnessed by (H+1,1); it joins the two components by the edge {H−2,H+2}. Cap **4** is then optimal because height 3 cannot supply a two-source mask.

## Across reference placements

At widths 16,32,64,128, exact census over the 3^d live reference choices finds that only this reflected pair needs earlier height above 2 for a two-source basis. It is also the unique pair reaching the worst later cap (respectively 9,17,33,65). Others attain a two-source basis by the smaller respective caps 6,9,17,33. This uniqueness at arbitrary width is not shown here.

There is a uniform upper bound for the worst later cap at large widths: at P≥128 the two parity lifts of the [arbitrary-sign theorem](https://github.com/eliottcassidy2000/math/blob/f65a2bda8cbea01afa85cc2fe5fe6d17ea5e4d34/research/gilbreath-arbitrary-single-negative-full-mixed-quotient-two-source.md) double later heights, while its three joining seams use later heights at most 10. The width-128 census therefore gives **65P/128** as an all-width upper bound for dyadic P≥128, versus the sharp blind-reference lower bound P/2+1.

Replay: find the first active later witness per two-source earlier gate and add graph edges in increasing height order. A union-find yields the first spanning cap. The earlier cap sorts by earlier rather than later height.

```js
const run=P=>{
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const gates=[],early=[];
for(let u=1;u<P;u++)for(let i=1,n=P-1-u;i<n;i++){const c=pc(i)+pc(n-i)-pc(n);if(!c)continue;const id=gates.length;gates.push([u,i,c===1]);if((u&(u-1))===0)early.push([u,i,id]);}
const cand=early.map(([u,i])=>gates.flatMap(([w,k],j)=>w>u&&k<=i&&((i-k)&~(w-u))===0?[j]:[]));const out=[];
for(let v=0;v<P;v++)for(let j=0;j<P-v;j++)if(!(v&j)){
const a=gates.map(([u,i,s])=>s!==Boolean(v>u&&i>=j&&!((i-j)&~(v-u))));
const M=early.map(([u,i],e)=>{const c=cand[e].find(k=>a[k]);return c!==undefined?[gates[c][0],i,i+u,u]:null;}).filter(Boolean);
function threshold(mode){let p=Array.from({length:P},(_,i)=>i),n=P-2,max=0;function root(x){while(x!==p[x]){p[x]=p[p[x]];x=p[x]}return x}
for(const e of M.slice().sort((a,b)=>a[mode]-b[mode])){const x=root(e[1]),y=root(e[2]);if(x!==y){p[x]=y;n--;max=e[mode];if(n===1)return max}}return -n}
out.push([v,j,threshold(0),threshold(3)]);
}
return out;
};
for(const P of [16,32,64,128]){
 const out=run(P),mx=Math.max(...out.map(a=>a[2]));
 console.log({P,mx,worst:out.filter(a=>a[2]===mx),
  earlyExceptions:out.filter(a=>a[3]>2)});
}
```

This is a depth cost for spans of paired frozen experiments. It does not assert that edited prime tapes are available or that the Gilbreath wall is proved.
