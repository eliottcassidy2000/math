# On 7#, the mixed two-prime lock is 24 except at the smaller prime 37

Let q<r be the two added sieve primes. If q≥31 and r>66, retaining the sieve primes themselves, the leading 1 persists on the 7# sieve sequence and the first binary tail is at **fold 24**, except when **q=37**, in which case it is **fold 26**. The gap row is fold zero. This replaces the previous mixed-capacity upper bound of 36 in part of its range by an exact answer. It does not concern actual consecutive primes.

The [mixed-capacity bound](https://github.com/eliottcassidy2000/abstract-structures/blob/e0d634076861b8afd3b07313fa3857be9eca3b49/research/gilbreath-wheel-mixed-prime-deletion-capacities.md) lets the smaller prime delete two arbitrary sites, whereas its deleted sites must be actual multiples of one prime with fixed relative spacing. To keep that information, first insert q into the reference period. Then apply the [one-deletion update](https://github.com/eliottcassidy2000/math/blob/5cd1e0778ccbb03d3e0f20bc475bbf20dfeb2d4a/research/littlewood-gilbreath-one-large-extra-prime-exact-transfer.md) to the q-enlarged wheel. Only the fourteen q from 31 through 89 need checking here; for q>89 the known two-prime threshold >60 already gives exact depth 24. The bare q-enlarged wheels all lock at 15.

| Smaller q | Exact depth L | Largest diameter of L+1 consecutive enlarged gaps | Last checked prefix site |
|---|---:|---:|---:|
| 31,41,43 | 24 | 124 | 113 |
| 47,53 | 24 | 122 | 113 |
| 59,61,67,71,73,79,83,89 | 24 | 120 | 113 |
| 37 | 26 | 132 | 127 |

Why the diameter test suffices: a fold-L cell starts at an actual survivor and needs L+2 surviving sites. Take L+3 sites from the enlarged wheel starting at that survivor. The L+2 sites after it lie in a diameter no larger than the number in the table. Since distinct odd multiples of r are at least 2r apart, at most one of those sites is removed. The exact single-deletion update therefore covers the cell. The prefix scan retains q itself, unlike the cyclic reference tail. Adding r does not change the scanned prefix: r itself is retained and its first possible deleted multiple is at least 11r. At the lock the leading 1 and binary tail are absorbing.

For sharpness, one remaining nonbinary cell at fold L−1 supplies a dependency window on the enlarged wheel with a designated deleted site and diameter at most the same bound. Translate it by a large multiple of 210q to place that site at a multiple of r, using gcd(210q,r)=1. Its next possible removal is too far away, so the entire audit witness occurs for every eligible r. The smaller q=37 really does change the sharp depth, not just a sufficient prime-size cutoff.

```js
function gaps(ps){let g=[2];for(const p of ps.slice(1)){let s=1,v=0;const h=[];for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0}}g=h;}return g;}
function audit(q,T=60){
 const old=gaps([2,3,5,7]),g=gaps([2,3,5,7,q]),l=g.length,at=i=>(i%l+l)%l,
   rows=[Uint8Array.from(g)],mx=[Math.max(...g)];
 for(let j=1;j<=T;j++){const R=rows.at(-1).map((x,i)=>Math.abs(x-rows.at(-1)[(i+1)%l]));rows.push(R);mx.push(Math.max(...R));}
 const X=new Uint8Array(T+3),Y=new Uint8Array(T+3);let L=0,w=-1,how=0;
 for(let i=0;i<l;i++){
  let x=X,y=Y;x[0]=g[i]+g[(i+1)%l];let t=0;
  for(;;t++){
   if(mx[t]<=2&&x.subarray(0,t+1).every(a=>a<=2))break;
   if(t===T)throw Error("unlocked");
   const R=rows[t];y[0]=Math.abs(R[at(i-t-1)]-x[0]);for(let j=1;j<=t;j++)y[j]=Math.abs(x[j-1]-x[j]);y[t+1]=Math.abs(x[t]-R[at(i+2)]);[x,y]=[y,x];
  }
  if(t>L){L=t;w=i;how=0;}if(t===L)how++;
 }
 let len=L+1,diam=0;
 for(let i=0;i<l;i++){let d=0;for(let j=1;j<=len;j++)d+=g[at(i+j)];diam=Math.max(diam,d);}
 const N=[2,3,5,7];let x=1,j=0;
 while(N.length<4+L+2){x+=old[j++%old.length];if(x===q||x%q)N.push(x);}
 let R=N.slice(1).map((x,i)=>x-N[i]);for(let t=0;t<=L;t++){if(R[0]!==1||(t===L&&R.slice(1).some(x=>x>2)))throw Error("prefix");R=R.slice(1).map((x,i)=>Math.abs(x-R[i]));}
 if(R.some(x=>x>2))throw Error("prefix tail");
 return [q,rows.findIndex((_,j)=>mx[j]<=2),L,w,how,diam,N.at(-1)];
}
const Q=[31,37,41,43,47,53,59,61,67,71,73,79,83,89],Z=Q.map(q=>audit(q));
if(JSON.stringify(Z.map(([q,b,l,w,n,D,P])=>[q,b,l,D,P]))!=="[[31,15,24,124,113],[37,15,26,132,127],[41,15,24,124,113],[43,15,24,124,113],[47,15,24,122,113],[53,15,24,122,113],[59,15,24,120,113],[61,15,24,120,113],[67,15,24,120,113],[71,15,24,120,113],[73,15,24,120,113],[79,15,24,120,113],[83,15,24,120,113],[89,15,24,120,113]]")throw Error("mixed-prime ledger");
```
