# Four physical dyadic grids and the sharp shared-anchor cost

Use the [three-grid eight-mover census](https://github.com/eliottcassidy2000/math/blob/2239f0e88ce9eb6bc303939c3a5b860efb6d9751/research/fermat-lonely-runner-three-physical-grids-eight-movers.md): sixteen total runners, threshold 1/16, eight movers not divisible by 16, and seven anchors divisible by 16 but not 256. A grid Q means all odd numerators over Q.

Adding grid 1024 to grids 128, 256 and 512 **does not** clear all profiles. Joint obstruction requires at least four anchors of valuation 4 or 5, in addition to an anchor of valuation 7; these bounds are simultaneously sharp. The four grids **do** clear every profile with at most three anchors of valuation 4 or 5.

In detail, failure at 256 requires one of the 91 exact covers (13 dilation orbits). Failure at 128 then requires a valuation-seven anchor by the cited census. After fixing the movers modulo 1024, a mover-safe phase at 512 contributes one named signed residue mod 32, and one at 1024 contributes a signed residue mod 64. Anchors depend only on those residues. Anchor valuations 6 and 7 are harmless on both of these finer grids; 4 and 5 contribute known *joint* masks, not independent choices on each grid. The two quotients have 8+16=24 names. Cover the survivor set by the smallest number of joint masks. As a recurrence, select a still-uncovered name, branch over actual masks containing it, and remove the selected mask's names from the unresolved set. Every step deletes at least one named site.

Below are the minimum joint anchor costs over all four lifts of each of the eight movers, by valuation profile (order 0,1,2,3). Repeated entries correspond to distinct dilation orbits at 256.

| Profile | Joint minimum costs |
|---|---|
| (8,0,0,0) | 9 |
| (0,8,0,0) | 8 |
| (0,2,4,2) | 8 |
| (0,4,2,2) | 8 |
| (0,4,0,4) | 8 |
| (0,0,6,2) | 6,7 |
| (0,0,8,0) | 6 |
| (0,0,4,4) | 6,6,6 |
| (0,0,2,6) | 5 |
| (0,0,0,8) | 4 |

Sharp example: movers [8,24,40,56,72,88,104,120], anchors [16,48,80,464,128,64,192]. All four grids fail. On the next grid, 55/2048 is lonely. Thus this is a counterexample to a four-grid certificate, not to the conjecture. For sixteen total runners, six anchors at most can still be used after reserving the valuation-seven anchor. This rules out the individual orbits with minimum ≥7, not the entire profile with both 6 and 7.

## Separate exact-cover census on other denominators

At Q=512,1024,2048,4096 the exact cover counts by eight movers are 30,60,120,240, each in four dilation orbits. All these covers use a single valuation. For a **homogeneous** cover this classification holds in general: in the effective modulus Q/2^j the bad set is a transversal of the subgroup of order 8. The [transversal kernel theorem](https://github.com/eliottcassidy2000/math/blob/6be02bf6cc3e62cd230c72b37fb7e3a359653f8f/research/hardy-lonely-runner-dyadic-mask-rank-and-recursion.md) forces an exact-cover multiplicity minus its constant average to be constant on each subgroup coset. Exactly eight guards then fill one coset. This explains the geometric growth of the pure counts but does not prove permanent absence of mixed covers.

## Exact replay (JavaScript)
```js
const G=q=>Array.from({length:q/4},(_,i)=>2*i+1);
const mag=(x,q)=>Math.min(x%q,q-x%q);
const safe=(v,r,q)=>16*mag(v*r,q)>=q;
const full=n=>(1n<<BigInt(n))-1n;
function covers(q){
  const g=G(q), by=g.map(()=>[]), W=[];
  for(let v=1;v<q/2;v++)if(v%16){
    const B=g.reduce((z,r,i)=>safe(v,r,q)?z:z|1n<<BigInt(i),0n);
    g.forEach((_,i)=>{if(B>>BigInt(i)&1n)by[i].push([v,B]);});
  }
  function walk(s,V){
    if(!s){W.push(V);return;}
    let best=null;
    for(let i=0;i<g.length;i++)if(s>>BigInt(i)&1n){
      const a=by[i].filter(([,B])=>(B&s)===B);
      if(!a.length)return;
      if(!best||a.length<best.length)best=a;
    }
    for(const [v,B] of best)walk(s^B,[...V,v]);
  }
  walk(full(g.length),[]);
  return W;
}
const key=V=>V.slice().sort((a,b)=>a-b).join(',');
const reps=[...new Set(covers(256).map(V=>G(256).map(r=>key(V.map(v=>mag(v*r,256)))).sort()[0]))].map(s=>s.split(',').map(Number));
if(reps.length!==13)throw Error('orbit count');
const A=[];
for(let v=16;v<512;v+=16){
  let b=0;
  for(let j=0;j<24;j++)if(!safe(v,2*(j<8?j:j-8)+1,j<8?512:1024))b|=1<<j;
  if(b&&!A.includes(b))A.push(b);
}
const by=Array.from({length:24},(_,i)=>A.filter(b=>b>>i&1));
const memo=new Map([[0,0]]);
function cost(s){
  if(memo.has(s))return memo.get(s);
  let z=99;
  for(const a of by[31-Math.clz32(s&-s)])z=Math.min(z,1+cost(s&~a));
  memo.set(s,z);return z;
}
const qs=[512,1024];
const pj=qs.map((q,i)=>G(q).reduce((a,r,t)=>{
  let j=i*8+((mag(r,i?64:32)-1)>>1);a[j]=(a[j]??0n)|1n<<BigInt(t);return a;
},[]));
const output=[];
for(const V of reps){
  const masks=V.map(v=>Array.from({length:4},(_,w)=>qs.map(q=>G(q).reduce((z,r,t)=>safe(v+256*w,r,q)?z|1n<<BigInt(t):z,0n))));
  let min=99;
  function walk(i,x,y){
    if(i===8){
      let s=0;
      for(let j=0;j<8;j++)if(x&pj[0][j])s|=1<<j;
      for(let j=8;j<24;j++)if(y&pj[1][j])s|=1<<j;
      min=Math.min(min,cost(s));return;
    }
    for(const [a,b] of masks[i])walk(i+1,x&a,y&b);
  }
  walk(0,full(128),full(256));
  output.push(min);console.log(V,min);
}
if(output.join()!=='9,8,8,8,8,6,6,7,6,6,5,6,4')throw Error(output);
const V=[8,24,40,56,72,88,104,120,16,48,80,464,128,64,192];
if([128,256,512,1024].some(q=>G(q).some(r=>V.every(v=>safe(v,r,q)))))throw Error('sharpness');
if(!V.every(v=>safe(v,55,2048)))throw Error('next grid');
for(const q of [512,1024,2048,4096]){
  const W=covers(q);
  if(W.length!==15*q/256||W.some(V=>new Set(V.map(v=>v&-v)).size!==1))throw Error('census '+q);
}
```
