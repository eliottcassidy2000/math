# Three wraps: eleven adaptive reads identify the whole order with two faults

On [the original rooted three-wrap board](https://github.com/eliottcassidy2000/abstract-structures/blob/30020dfd504b058b16cb0cd04a7ea9703ee78b81/concepts/curvature-and-duality/collatz-three-wrap-rival-order-eight-adaptive-reads.md), allow all 20 tables and products P<4M. The exact adaptive budget for full order under **two** bad replies is **eleven** on both rails, with distinct physical cells on sufficiently large common root progressions. This extends the earlier eight-read, one-fault theorem. It is a result about this particular older board and not the fresh one-wrap construction.

**Lower bound.** In a padded tree of depth ten, each true hypothesis has 1+10+45=56 distinct two-lie transcripts: different sets of corrupted reply positions first differ at the first differing position, regardless of which query is then chosen. Full identification requires disjoint transcript sets. Twenty times 56 exceeds 2^10, so eleven is necessary even without a wrap cap.

**Upper bound.** The two rails have the same 42 nonconstant raw profiles after subtracting the known product parity. Use masks x,y,z for the least possible number of lies 0,1,2 for each candidate. Test every useful query and need both answer branches. At eleven the verified tree succeeds, and no path repeats a profile more than five times. The recurrence in the replay also verifies that *nine* is impossible for branch-only among the same profiles, leaving **10–11** for that weaker objective unless depth ten is separately decided.

**Lift.** Every raw profile below the cap has an integer product interval of length at least twelve on the sample roots. The affine endpoints, with slopes and intercepts scaled by 242, remain ordered on the common progression. Choose up to five integer products for each needed profile inside its interval, affine in the common root parameter. The interval grows or stays constant, so use fixed offsets from its left endpoint. For each such product choose a separate prime greater than four not dividing its affine leading coefficient; CRT ensures divisibility at all the same roots. The other factor is then <M because the product is <4M. This proves a physical square with radius <M and distinct products on infinite subprogressions, not a square-root-sized common-aperture claim.

```js
const F=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const D=242, U=(1<<20)-1, K=1<<20, K2=K*K;
function sweep(r,M){
 const B=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]);
 const O=B.map(([a,b,d])=>(a*M+d)/b);
 if(O.some(m=>m%1536!==r))throw Error("root");
 const ev=[[0,0],[4*D,0]];
 for(const [a,b,d] of B)for(const h of [0,12])for(let j=1;j<=4;j++)
  ev.push([j*a*D/b,j*(d+b*h)*D/b]);
 ev.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const val=([a,b])=>(a*M+b)/D, seen=new Map();
 for(let i=1;i<ev.length;i++){
  const P=val(ev[i-1]), H=val(ev[i]);if(H<P||P%1||H%1)throw Error("event order");
  if(P>=4*M||P===H)continue;
  const mask=O.concat(O.map(m=>m+12)).reduce((s,m,j)=>s|((Math.floor(P/m)&1)<<j),0);
  if(mask&&mask!==U)seen.set(mask,Math.max(seen.get(mask)||0,H-P));
 }
 if(seen.size!==42||Math.min(...seen.values())<12)throw Error("profiles");
 return [...seen.keys()];
}
const pc=new Uint8Array(K);for(let u=1;u<K;u++)pc[u]=pc[u>>1]+(u&1);
function solve(Q,branch,D){
 const memo=new Map(),half=1023;
 function opp(a,b){return branch?((a&half)&&(b&~half))||((a&~half)&&(b&half)):a&&b&&((a|b)&((a|b)-1));}
 function go(x,y,z,d){
  y&=~x; z&=~(x|y); const s=x|y|z;if(!opp(s,s))return true;
  if(!d||(d<=4&&opp(x,x))||(d<=3&&opp(x,y))||(d<=2&&(opp(x,z)||opp(y,y)))||(d<=1&&opp(y,z)))return false;
  if(!branch&&pc[x]*(1+d+d*(d-1)/2)+pc[y]*(1+d)+pc[z]>2**d)return false;
  const key=(x|z)+(y|z)*K+d*K2;if(memo.has(key))return memo.get(key)>0;
  const opts=[],v0=d+(d-1)*(d-2)/2,flag=s&-s;
  for(let j=0;j<Q.length;j++){
   const q=Q[j]&s,r=s^q;if(!q||!r)continue;
   const vol=(q,r)=>pc[x&q]*v0+pc[(y&q)|(x&r)]*d+pc[(z&q)|(y&r)];
   const w=Math.max(vol(q,r),vol(r,q));if(!branch&&w>2**(d-1))continue;
   const c=q&flag?r:q;
   if(!opts.some(t=>t[0]===c))opts.push([c,w,j]);
  }
  opts.sort((a,b)=>a[1]-b[1]);
  for(const [q,w,j] of opts){
    const r=s^q;
    if(go(x&q,(y&q)|(x&r),(z&q)|(y&r),d-1)&&go(x&r,(y&r)|(x&q),(z&r)|(y&q),d-1)){
      memo.set(key,j+1);return true;
    }
  }
  memo.set(key,0);return false;
 }
 const yes=go(U,0,0,D);let repeat=0;
 if(yes){function walk(x,y,z,d,t){
  y&=~x;z&=~(x|y);if(!opp(x|y|z,x|y|z))return;
  const q=Q[memo.get((x|z)+(y|z)*K+d*K2)-1],r=U^q,s=t.concat(q);
  repeat=Math.max(repeat,s.filter(j=>j===q).length);
  walk(x&q,(y&q)|(x&r),(z&q)|(y&r),d-1,s);
  walk(x&r,(y&r)|(x&q),(z&r)|(y&q),d-1,s);
 }walk(U,0,0,D,[]);}
 return [yes,repeat];
}
const a=sweep(297,14719785),b=sweep(1227,15760587);
if(b.some(x=>!a.includes(x)))throw Error("rail mismatch");
const [ok,repeat]=solve(a,false,11);
if(!ok||repeat>5)throw Error("eleven-read tree");
if(solve(a,true,9)[0])throw Error("branch-only nine-read lower");
```

The quick rejection in the recursion uses the rule that two conflicting candidates with total unused lie budgets at least the remaining depth can always share some continuation; the full-order volume bound is the same counting argument as at the root. The arithmetic construction supplies fresh literal products; it never rereads a single physical cell.