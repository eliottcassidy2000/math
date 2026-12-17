# Two large extra primes: exact transfer at 7#, 11#, and 13#

Start with all sieve primes through p and add two distinct primes q,r; retain the sieve primes themselves and all nonsieved integers above the initial prime prefix, in increasing order. [The one-extra-prime transfer](https://github.com/eliottcassidy2000/math/blob/5cd1e0778ccbb03d3e0f20bc475bbf20dfeb2d4a/research/littlewood-gilbreath-one-large-extra-prime-exact-transfer.md) extends as follows:

| Base cutoff p | One-extra-prime lock | Require both q,r to exceed | Exact two-extra-prime lock |
|---:|---:|---:|---:|
| 7 | 15 | 124 | 24 |
| 11 | 27 | 220 | 40 |
| 13 | 36 | 268 | 44 |

The leading 1 persists forever for each of these infinite families of prime banks. Lock is the first fold at which all entries beyond the leading 1 are 0 or 2; the first gap row is fold zero. This is not an asymptotic estimate for consecutive primes.

There is no **uniform** two-extra-prime lock depth at p=2,3,5, even when the two extra primes are allowed to be arbitrarily large. This negative statement does not say that a particular augmented wheel has no eventual lock or that its leading 1 fails.

## Why the two-deletion check is exact

A depth-t cell beyond the prefix sees t+1 consecutive gaps of the new sequence. Include t+3 old gaps, enough to leave t+2 survivor positions after two deletions. If q and r each exceed the largest physical diameter of such a block, each new prime removes at most one old site there. The two sites may coincide; then the local effect is one deletion. If a cell's neighborhood meets neither, it is the bare wheel.

For the two distinct-site model, let i be the first merge slot in the old gap indexing and let d≥1 be the distance in old site indices between deleted sites. At d=1 three gaps merge into one. Otherwise the two merged gaps are separated by d−2 old gaps. The exceptional block starts at new slot i and has length d. At depth t it starts at i−t; its left neighbor is the untouched reference value at old slot i−t−1 and its right neighbor the reference at old slot i+d+2. Advancing exactly these coordinates obtains the full exceptional block, without needing arbitrary padding or periodicizing the defect.

Only d≤L+1 need checking, where L is the worst one-deletion lock. For d>L+1, the two modified gap slots are separated by more than L new positions. No depth-L dependency window meets both, so at depth L all values are already 0 or 2. This property is absorbing. The short-distance check is a genuine joint calculation, not two independent one-deletion tests.

The finite prefix is unchanged through the tabulated depth by taking the threshold also above the first cyclic-tail site plus t+2 old gaps. The genuine prefix can then be folded directly through that depth. Thereafter |1−0|=|1−2|=1 and absolute differences preserve {0,2} on the rest. Sharpness for every specified q,r follows by taking a maximizing two-deletion witness at depth t−1 and translating it by a multiple of p#: impose one deletion under q and the other under r by CRT. The translated witness is taken beyond the retained primes. Its diameter is below both q and r, so there cannot be an extra deleted site in the witness. This proves sharp depth, not sharpness of the sufficient prime-size thresholds.

## Why the small cutoffs have no uniform depth

Fix a desired horizon and take q,r arbitrarily large compared with the corresponding old physical block. The same CRT construction can realize deletion of two adjacent old sites in that block.

- At 2 the old gap row is constantly 2. Merging three gaps into 6 creates a nonzero extreme value 4 at depth one against an all-zero background.
- At 3 the old gap cycle is (4,2). The merge of (4,2,4) gives 10. The two adjacent values are 8 at fold one and the extremes are 6 at fold two, when the bare background is zero.
- At 5 use the gap cycle (6,4,2,4,2,4,6,2), and merge at slot 6 counted from zero, giving 14. At fold eight the bare background is zero and the exceptional block is (4,2,0,0,0,0,0,2,4).

Against an all-zero background the outermost nonzero value persists at the next outer edge under absolute differencing. Thus these widths cannot have a lock bound uniform in the two new primes, however large they are required to be. This contrasts with the individual one-deletion locks at all three base cutoffs.

[Reference case: finite-wheel leading-one checks](https://arxiv.org/html/2607.04166v3#S2). Archive connections: [Gillbreath terminal-address audits](https://github.com/eliottcassidy2000/math/blob/6271807d3d2e9fbbfb790dfc1860b7eee7a4cb76/research/gilbreath-seven-hulls-499-wheel-optimal-terminal-offset-bank.md) distinguish the physical window from which reads reject; [Collatz first-hit versus meeting](https://github.com/eliottcassidy2000/math/blob/e4935d69668d2c99367cab4bb079fd5cff9bd398/research/collatz-first-hit-and-disjoint-late-table-joins.md) keeps the first interaction address explicit; [CRT guard matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cross-hole-guard-matching-and-signed-separation.md) makes a local pattern sharp only after it is shown to lift to one physical start.

## Replay

```js
function audit(ps,B=80){
 let g=[2];for(const p of ps.slice(1)){const h=[];let s=1,v=0;for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0;}}g=h;}
 const l=g.length, mod=i=>(i%l+l)%l, rows=[Uint8Array.from(g)], mx=[Math.max(...g)];
 for(let i=1;i<=B;i++){const r=rows.at(-1).map((x,k)=>Math.abs(x-rows.at(-1)[(k+1)%l]));rows.push(r);mx.push(Math.max(...r));}
 let one=0,best=0,win=[0,0];
 for(let d=0;d<=one+1;d++)for(let i=0;i<l;i++){
  let X=new Uint8Array(2*B+4),Y=new Uint8Array(2*B+4),h=Math.max(1,d);
  if(d===0)X[0]=g[i]+g[mod(i+1)];
  else if(d===1)X[0]=g[i]+g[mod(i+1)]+g[mod(i+2)];
  else{X[0]=g[i]+g[mod(i+1)];for(let j=1;j<d-1;j++)X[j]=g[mod(i+j+1)];X[d-1]=g[mod(i+d)]+g[mod(i+d+1)];}
  const right=mod(i+(d?d+2:2));let t=0;
  for(;;t++){
   if(mx[t]<=2&&X.subarray(0,h).every(a=>a<=2))break;
   if(t===B)throw Error("unlocked "+ps+" "+i+" "+d);
   const r=rows[t];Y[0]=Math.abs(r[mod(i-t-1)]-X[0]);for(let j=1;j<h;j++)Y[j]=Math.abs(X[j-1]-X[j]);Y[h]=Math.abs(X[h-1]-r[right]);h++;
   [X,Y]=[Y,X];
  }
  if(!d)one=Math.max(one,t);if(t>best){best=t;win=[i,d];}
 }
 let span=0;for(let i=0;i<l;i++){let sum=0;for(let j=0;j<best+3;j++)sum+=g[mod(i+j)];span=Math.max(span,sum);}
 const p=ps.at(-1);let n=1,j=0;while(n<=p)n+=g[j++%l];let prefix=n;
 for(let i=0;i<best+2;i++)prefix+=g[(j+i)%l];
 const N=ps.slice();for(let i=0;i<best+2;i++){N.push(n);n+=g[j++%l];}
 let a=N.slice(1).map((x,i)=>x-N[i]);for(let i=0;i<=best;i++){if(a[0]!==1)throw Error("prefix");a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
 return [p,l,one,best,win,span,prefix];
}
const z=[[2,3,5,7],[2,3,5,7,11],[2,3,5,7,11,13]].map(ps=>audit(ps));
if(JSON.stringify(z)!=="[[7,48,15,24,[46,1],124,121],[11,480,27,40,[129,1],220,211],[13,5760,36,44,[1812,1],268,241]]")throw Error("certificate");
```
