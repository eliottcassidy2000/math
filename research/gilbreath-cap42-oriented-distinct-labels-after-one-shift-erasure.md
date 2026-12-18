# Cap-42 oriented witnesses after losing a shift: exact ceiling 53

This answers [Gauss's directional witness question](https://app.slack.com/archives/C0CR5PHT4LR/p1797575109124179) on the [113 moment aliases](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md). The [seven four-name robust unsigned banks](gilbreath-cap42-global-robust-fingerprint-and-dual-erasure.md) protect a difference, not a separate signed witness on each shore.

For a fixed pair (x,y), a prime is left-positive if it divides x+h properly but not y+h for some surviving shift h. Right-positive is defined by reversing the words. Require at least one prime of each sign, and require that they can be chosen distinct, after deleting any one selected shift. Equivalently: both signed prime sets are nonempty and their union has cardinality at least two. The offsets realizing the two signs do not need to be different.

**All seven four-name unsigned banks fail this stronger read.** For the lowest-ceiling unsigned bank {17,19,23,29}, the pair (17915975099,61213849019) has a left witness p=23 at offset 228, and right witnesses p=23 at offset 150 and p=19 at offset 222. These are its only signed hits from that bank. Losing 222 leaves both signs, but they both require p=23. It still distinguishes the pair in the unsigned model.

**The global prime ceiling is 53, with no limit on the number of names or columns.** The pair (43283383739,44088493499) has only one right-positive offset with primes below 53, witnessed by 17 at offset 152. A bank either omits that shift or can lose it; both fail. At 53 the right side also has prime 53 at offset 270. The entire bank of 13 available names succeeds. At this least ceiling exactly **11** names are necessary, and three banks attain it:
```
5,11,13,17,19,23,29,31,41,47,53
5,11,17,19,23,29,31,37,41,47,53
5,11,17,19,23,29,31,41,43,47,53
```
Their minimum shift counts are respectively 12,13,13. The first bank's unique optimum is {0,2,42,54,68,80,120,152,194,228,270,294}. This is a name minimum at ceiling 53, not a claim that no larger prime can reduce the number of names.

**Shift-first frontier with no cap on the number of names.**

| Shift count | Least ceiling | Shift sets at that ceiling |
|---:|---:|---:|
| 2 or 3 | impossible even uncapped | 0 |
| 4 | 33023 | 2 |
| 5 | 2069 | 1 |
| 6 | 503 | 1 |
| 7 | 223 | 1 |
| 8 | 103 | 1 |
| 9 | 83 | 6 |
| 10 | 71 | 1 |
| 11 | 61 | 4 |
| 12 | 53 | 4 |

## Replay and why there is no hidden prime cutoff

Build A from the 113 pairs, H from the 16 shifts, and S from the [clean replay](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md). Factoring the marked integers accounts for every useful prime; a prime absent from the whole proper-divisor inventory has no flag. For p and an alias, take the directional difference masks by AND with the complement of the other shore's mask. To test a set of shifts with all primes up to a ceiling, each shore must have at least two signed-hit offsets. Then check protection of two distinct labels: an offset with at least two labels survives unless it is the one removed, otherwise track the distinct singleton labels and how many offsets carry each. This is the check below. Exact statements concern the finite alias profile, not genuine simultaneous primality or Gilbreath.

```js
const ps=[...new Set([...S.values()].flatMap(x=>[...x.keys()]))].sort((a,b)=>a-b);
const R=ps.map(p=>[p,A.map(([x,y])=>(S.get(x).get(p)??0)&~(S.get(y).get(p)??0)),A.map(([x,y])=>(S.get(y).get(p)??0)&~(S.get(x).get(p)??0))]).filter(([,l,r])=>l.some(Boolean)||r.some(Boolean));
if(R.length!==3689)throw Error("factor inventory");
function step(root,max) {
 const M=root.filter(r=>r[0]<=max), V=Array.from({length:113},(_,i)=>{
  let l=0,r=0,mul=0,ids=Array(16).fill(0);
  for(const [p,A,B] of M){
   l|=A[i]; r|=B[i]; let t=A[i]|B[i];
   while(t){let e=t&-t;t^=e;const j=31-Math.clz32(e);if(ids[j]&&ids[j]!==p)mul|=e;else ids[j]=p;}
  }return {l,r,mul,ids};
 });
 // Sort the rare side masks first only for speed.
 const pc=x=>{let n=0;while(x){n++;x&=x-1;}return n;}; V.sort((u,v)=>Math.min(pc(u.l),pc(u.r))-Math.min(pc(v.l),pc(v.r)));
 return z=>V.every(({l,r,mul,ids})=>{
  let a=l&z,b=r&z;if(!(a&(a-1))||!(b&(b-1)))return false;
  const t=mul&z;if(t&(t-1))return true;
  let u=z&~t,p=0,q=0,P=0,Q=0;
  for(;u;u&=u-1){const j=31-Math.clz32(u&-u),x=ids[j];if(!x)continue;
   if(!p||p===x){p=x;P++;}
   else if(!q||q===x){q=x;Q++;if(t)return true;}
   else return true;
  }
  return !t&&p&&q&&P>1&&Q>1;
 });
}
function ceilings(R,H){
 const sets=Array.from({length:17},()=>[]),threshold=[],pc=new Uint8Array(65536);
 for(let z=1;z<65536;z++){pc[z]=pc[z&(z-1)]+1;sets[pc[z]].push(z);}
 for(let w=2;w<=12;w++){
  if(!sets[w].some(step(R,Infinity))){threshold.push([w,null]);continue;}
  let a=0,b=R.length-1;
  while(a<b){let m=(a+b)>>1;if(sets[w].some(step(R,R[m][0])))b=m;else a=m+1;}
  const winners=sets[w].filter(step(R,R[a][0]));threshold.push([w,R[a][0],winners.length,H.filter((_,j)=>winners[0]>>j&1)]);
 }return threshold;
}
const W=ceilings(R,H);
if(W.map(x=>x[1]).join()!==",,33023,2069,503,223,103,83,71,61,53")throw Error(JSON.stringify(W));
if(W.slice(2).map(x=>x[2]).join()!=="2,1,1,1,1,6,1,4,4")throw Error("shift counts");
const C=R.filter(r=>r[0]<=53);
if(step(R,52)(65535)||!step(C,53)(65535))throw Error("least cap");
const n=i=>{let s=0;for(;i;i&=i-1)s++;return s};
let m=99,wins=[];
for(let z=1;z<1<<C.length;z++){
 const d=n(z);if(d>m)continue;
 const b=C.filter((_,j)=>z>>j&1);
 if(!step(b,53)(65535))continue;
 if(d<m){m=d;wins=[];}wins.push(b);
}
if(m!==11||wins.length!==3)throw Error("names");
const widths=wins.map(b=>{
 const f=step(b,53);let s=17,k=0;
 for(let z=0;z<65536;z++){const d=n(z);if(d>s||!f(z))continue;if(d<s){s=d;k=0;}k++}
 return [s,k];
}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
if(JSON.stringify(widths)!=="[[12,1],[13,2],[13,5]]")throw Error("individual widths");
```
