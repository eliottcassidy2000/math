# Fast mixed-erasure play can require a larger installed menu

Extend [static cores versus adaptive first moves](https://github.com/eliottcassidy2000/math/blob/4d55b19aeb794cd311e437d8e73f3dfb8ca7daa1/research/gilbreath-six-chunk-mixed-fault-optimal-starts-and-static-cores.md) by pricing the number of shift names that must be **installed before play**, separately from the number used on any one branch. Prime labels are lost globally and hidden, whole shift losses are flagged, and the data are the same 62 words.

| Prime ceiling | Shift / prime losses | Fixed optimum | Adaptive budget | Minimum installed shifts at that budget | Number of minimum installed menus |
|---:|---:|---:|---:|---:|---:|
|149|2 / 1|12|9|12|3|
|12037|3 / 3|13|10|13|19|
|179902501|3 / 3|9|7|13|2|
|179902501|3 / 3|9|8|9|53|
|Uncapped|3 / 3|8|7|8|58|

At ceiling 179902501, saving one worst-case read (eight down to seven) costs **four extra installed shifts**. One of the two minimum thirteen-shift menus is all shifts except 80,150,200, and its only optimal opening read is 144. The two menus respectively admit opening sets {144} and {144,270}; none of the minimum menus can start at 68, even though 68 can start a seven-read strategy with all shifts installed. At ceiling 149 and two/one losses, only three of the seven minimum static banks can attain nine adaptive reads when used as menus.

## Replay and exact justification

Every installed menu U must also be an admissible static bank. Otherwise one word and a set of lost shifts and prime labels would remove all vetoes on U, killing every policy inside it. This necessity is an exact prefilter, not a claim that every such menu admits the target horizon. For the second test run the existing mixed-fault recurrence with the initial unread set restricted to U; only use b or |U| slots, whichever is smaller, before reserving e erasures. Clean and erased moves then have the same semantics and all terminal negatives still use Q(N). Exhaustively enumerate all 2^16 possible menus. The maximum branch length and the union of branch labels are thus independently certified.

Use F (prime factor lists at each word and each named shift) and H as in the [mixed-fault replay](https://github.com/eliottcassidy2000/math/blob/94862ec75965dc670ee749a422e75518c06f233d/research/gilbreath-six-chunk-simultaneous-shift-and-prime-erasures.md).
```js

function menus(cap,e,f,horizon){
 const Pc=new Uint8Array(65536);Pc.fill(f+1);Pc[0]=0;const pc=new Uint8Array(65536);
 for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
 for(const row of F){
  const P=[...new Set(row.flat().filter(p=>p<=cap))],m=new Map(P.map((x,i)=>[x,1n<<BigInt(i)])),B=row.map(r=>r.reduce((s,p)=>s|(m.get(p)||0n),0n)),U=[0n];
  for(let u=1;u<65536;u++){const v=u&-u,z=U[u^v]|B[31-Math.clz32(v)];U[u]=z;let c=0;for(let x=z;x&&c<Pc[u];x&=x-1n)c++;if(c<Pc[u])Pc[u]=c;}
 }
 const lim=Array.from(Pc);for(let k=0;k<e;k++)for(let u=65535;u>0;u--)for(let w=u;w;w&=w-1)lim[u]=Math.min(lim[u],lim[u^(w&-w)]);
 const me=new Map(),cl=new Map();
 function clean(N,V,b){if(Pc[N]>f)return true;if(!b||Pc[N|V]<=f)return false;const key=[N,V,b].join();if(cl.has(key))return cl.get(key);
  for(let w=V;w;w&=w-1){const a=w&-w;if(clean(N|a,V^a,b-1)){cl.set(key,true);return true;}}cl.set(key,false);return false;}
 function ok(N,V,b,e){if(Pc[N]>f)return true;if(b<=e||pc[V]<e+1||!clean(N,V,Math.min(b,pc[V])-e))return false;if(!e)return true;
 const key=[N,V,b,e].join();if(me.has(key))return me.get(key);
 for(let w=V;w;w&=w-1){const a=w&-w;if(ok(N|a,V^a,b-1,e)&&ok(N,V^a,b-1,e-1)){me.set(key,true);return true;}}
 me.set(key,false);return false;}
 const c=Array.from({length:17},()=>[0,0]);let m=17,best=-1,allBest=[];
 for(let u=1;u<65536;u++)if(lim[u]>f){
  const s=pc[u];c[s][0]++;if(!ok(0,u,horizon,e))continue;c[s][1]++;
  if(s<m){m=s;best=u;allBest=[];}if(s===m)allBest.push(u);
 }
 const unpack=u=>H.filter((_,i)=>u>>i&1);
 const optimalStarts=allBest.map(u=>{const out=[];for(let w=u;w;w&=w-1){const a=w&-w;if(ok(a,u^a,horizon-1,e)&&(!e||ok(0,u^a,horizon-1,e-1)))out.push(H[31-Math.clz32(a)]);}return out;});
 return {cap,e,f,horizon,m,best:unpack(best),c,allBest:allBest.map(unpack),optimalStarts};
}
const caseData=[[149,2,1,9,12,3],[12037,3,3,10,13,19],[179902501,3,3,7,13,2],[179902501,3,3,8,9,53],[Infinity,3,3,7,8,58]];
for(const [c,e,f,b,w,n] of caseData){
 const z=menus(c,e,f,b);
 if(z.m!==w||z.allBest.length!==n)throw Error("installed-menu census");
 console.log(c,e,f,b,z.m,z.allBest.length,z.optimalStarts);
}
```

Archive parallels: [distinct-address modulus menus](https://github.com/eliottcassidy2000/math/commit/f7d349f644db3d139cc157e8e2746d83f0f07dd0) distinguish adaptive indices from a pooled hardware list; [span-498 gateway menus](https://github.com/eliottcassidy2000/math/commit/cc3cfcbd60dd3fe1701d87aa37beef235b07a846) show independently minimal resources need not be jointly attainable; [strided cubic banks](https://github.com/eliottcassidy2000/math/commit/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1) preserve named reads under transfer rather than granting new read positions. This is finite, not the infinite prime wall.

## Least ceiling when both time and menu are optimal

With three losses of each kind, asking for seven reads on any branch and only eight installed shifts forces a ceiling of at least **1688577773**, sharp. Exactly two eight-shift menus work at this first ceiling: {2,42,54,68,80,144,194,228} and {2,42,54,68,120,144,228,270}. There are 47 feasible static eight-shift menus there; at the preceding useful prime ceiling 1688455787 there are 42, but none supports seven adaptive reads. To replay, restrict the menus loop to popcount eight, run the two ceilings with e=f=3 and horizon seven, and verify there is no useful prime between them in the factor list. Monotonicity in the ceiling gives the claimed minimum. Contrast the unconstrained-menu seven-read ceiling 179902501.
