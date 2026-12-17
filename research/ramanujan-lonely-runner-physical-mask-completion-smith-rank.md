# Möbius and Smith ranks of the thirteen-time physical completion bank

The [thirteen marked times in the recursive shape bound](https://github.com/eliottcassidy2000/math/blob/a3f17548fb23a92aefa48c652de63058c53e57e1/research/gauss-lonely-runner-recursive-tensor-and-lap-bound.md) have a sharp **physical** completion quotient. This is about joining blocks of runners on a finite bank, not improving the shape constant or settling a prime gate. It complements the [one-speed continuation census for 22 times](https://github.com/eliottcassidy2000/math/blob/87a62b8a5c3437f896d2df51fb3d32de36bcfbfa/research/lonely-runner-twenty-two-time-cover-tensor-and-recursion.md); here both sides may use several speeds.

| Ceiling for normalized speeds | Distinct one-speed masks | Distinct unions | Runners per block sufficient to reach every union | Rank over every field |
|---|---:|---:|---:|---:|
| 1/14 | 23 | 400 | 4 | 96 |
| 1/7 | 44 | 7936 | 6 | 7680 |
| 1/5 | 55 | 8192 | 5 | 8192 |

At 1/14 the 400 unions have exactly **112 distinct decision signatures** against all physical continuations in this bank; a fixed binary message therefore costs seven bits. Counting arbitrary weighted realizations instead has an integer bilinear contraction of rank **96**, with 96 unit Smith factors, not 112. Every mask in the three table rows can be attained in an open bin; both blocks can use pairwise distinct rational speeds by avoiding finitely many points and then rescaling to integer speeds with a common maximum. The per-block budgets fit within the fourteen nonfastest speeds.

The exact first ceiling for the whole 8192-state powerset is **65/344**, reached already at equality. Union cannot create a singleton unless it is already a single-speed mask. The last singleton to appear is the mark at normalized time 21/2. All thirteen singletons exist at that ceiling, whereas this one does not below it. This is a sharp threshold for this mask bank, not for lonely times.

## Join matrix and the integral contraction

Let L be the finite union closure of the legal masks with empty mask adjoined and top T equal to all marks. Put B[A,B']=1 if A union B'=T and 0 otherwise. Write Z[A,U]=1 if A is contained in U, and write mu for the Möbius function of L. The [Lindström semilattice mechanism](https://doi.org/10.2307/2035991) here takes the elementary form
```
B = Z diag(mu(U,T)) Z^t .
```
Indeed the sum of mu(U,T) over U containing A union B' is 1 exactly at the top. The zeta matrix is integral unitriangular, so the diagonal displayed above is integrally equivalent to B. In all three counts mu is 0 or ±1; this proves the field-independent ranks and the unit nonzero Smith factors. Two pure masks are decision-equivalent exactly when their Z rows agree on the nonzero Möbius indices; multiplication by the invertible transpose cannot create another alias. This gives the 112 signatures, and supplies a reusable exact quotient when only **physical** complement blocks are admissible.

For a weighted count, send the sum of weights of local outcomes contained in U, for each live U; multiply the two messages coordinatewise, apply the signed Möbius coefficients, then sum. This gives the exact weighted number of full covers. Fewer linear channels cannot implement the same bilinear form for arbitrary weights, by its field rank. This is **sum-product counting**, not Gauss's max-product optimization profile, and does not claim a 96-coordinate max-product quotient. For a shared speed, condition on its actual common lift before contraction, as in the [coherent-time atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coherent-time-tensor-and-ranked-recursion.md). Distinct named tests and integral inversion also appear in the [prime-power incidence Smith calculation](https://github.com/eliottcassidy2000/math/blob/e5628644c2a57ab89858d9927535daae8864784c/research/ramanujan-frobenius-power-bank-cyclic-order-integral-smith.md); here the incidence order is mask inclusion instead of valuation.

## Exact replay

The strict blocker predicate is constant inside the open bins cut by the marked threshold crossings. The replay also checks the exact cut points (important at 65/344). Closure by another allowed mask is monotone and stops as soon as the finite family stops growing. This is a stopping rule for the finite quotient; it neither follows from nor extends Kleene self-reference into an unbounded proof.

```js
const D=2560000n,cap=[4400n,10000n],lim=1536000;
const gt=([a,b],[c,d])=>a*d>b*c,mul=([a,b],[c,d])=>[a*c,b*d],pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const mn=(x,y)=>gt(x,y)?y:x;
const phi=([a,b])=>[a*b**14n,(a+b)**15n];
const inv=[1n,14n],pref=mul([15n**15n,1n],pow(phi(inv),11)),bound=pow(cap,15);
function maxp(L,U){return phi(gt(L,inv)?L:gt(inv,U)?U:inv)}
const mx=(x,y)=>gt(x,y)?x:y;
function lapCap(A,B,C,E,withSlow){
 if(C===0n || (withSlow&&A===0n))return inv;
 const lo=[15n*D,16n*E],hi=[15n*D,16n*C],ranges=[];
 for(const [j,k] of withSlow?[[D,D],[A,B]]:[[D,D]]){
   const m=(15n*k+C)/(16n*C);
   if(m>200n)return inv;
   for(let i=0n;i<=m;i++)ranges.push([[(16n*i-1n)*D,16n*k],[(16n*i+1n)*D,16n*j]]);
 }
 ranges.sort((x,y)=>gt(x[0],y[0])?1:gt(y[0],x[0])?-1:0);
 let prob=[E,15n*D],cur=ranges[0];
 function read([l,r]){if(gt(l,hi)||gt(lo,r))return;if(l[0]<=0n){prob=inv;return;}prob=mx(prob,[l[1],16n*l[0]]);}
 for(const [l,r] of ranges.slice(1)){if(gt(l,cur[1])){read(cur);cur=[l,r]}else cur[1]=mx(cur[1],r);}
 read(cur);return prob;
}
const xs=[13n,15n,17n,19n,21n,23n,25n,27n,29n,31n,33n,41n,43n],full=(1<<xs.length)-1,S=10n**18n,[pn,pd]=phi(inv);
const cuts=[[0n,1n],[3n,5n]];
for(const x of xs)for(let k=0n;k<=x;k++)for(const s of [-1n,1n]){let t=[16n*k+s,8n*x];if(gt(t,cuts[0])&&gt(cuts[1],t))cuts.push(t);}
cuts.sort((a,b)=>gt(a,b)?1:gt(b,a)?-1:0);
const ed=cuts.filter((x,i)=>!i||gt(x,cuts[i-1]));
const bins=ed.slice(1).map((hi,i)=>{let lo=ed[i],[a,b]=[lo[0]*hi[1]+hi[0]*lo[1],2n*lo[1]*hi[1]],mask=0;
xs.forEach((x,j)=>{let z=x*a%(2n*b);if(8n*(z<b?z:2n*b-z)<b)mask|=1<<j;});
return {lo,hi,mask};});
function maskOf(L,U){let m=0;for(const {lo,hi,mask} of bins)if(!gt(lo,U)&&!gt(L,hi))m|=mask;return m;}
function maskAt([a,b]){let mask=0;xs.forEach((x,j)=>{let z=x*a%(2n*b);if(8n*(z<b?z:2n*b-z)<b)mask|=1<<j;});return mask}
function info(V){
 const gs=[...new Set(bins.filter(b=>gt(V,b.lo)).map(b=>b.mask).concat(ed.filter(e=>!gt(e,V)).map(maskAt),[maskAt(V)]))];
 let h=new Set([0]),layers=[1];for(;;){let q=new Set(h);for(let m of h)for(let g of gs)q.add(m|g);if(q.size===h.size)break;h=q;layers.push(h.size);}
 const top=gs.reduce((a,b)=>a|b,0),mu=new Int32Array(top+1);
 const H=[...h].sort((a,b)=>b-a);
 for(let a of H){
  let m=top^a,n=+(a===top);
  for(let s=m;s;s=(s-1)&m)n-=mu[a|s];mu[a]=n;
 }
 let hist={};for(let a of H)hist[mu[a]]=(hist[mu[a]]??0)+1;
 const live=H.filter(a=>mu[a]), signatures=new Map();let alias;
 if(H.length<=400)for(let a of H){let s=live.map(c=>+( (a&c)===a )).join("");if(signatures.has(s)&&s.includes("1"))alias??=[signatures.get(s),a];else signatures.set(s,a);}
 return {unique:gs.length,layers,hist,rank:live.length,decision:signatures.size,alias};
}
const z=info([1n,14n]),z2=info([1n,7n]),z3=info([1n,5n]);
if(JSON.stringify(z.layers)!=="[1,23,122,304,400]"||z.decision!==112||z.rank!==96||z.hist[1]!==48||z.hist[-1]!==48||z.hist[0]!==304)throw Error("tight");
if(z2.layers.at(-1)!==7936||z2.rank!==7680||z2.hist[1]!==3840||z2.hist[-1]!==3840)throw Error("mid");
if(z3.layers.at(-1)!==8192||z3.rank!==8192||z3.hist[1]!==4096||z3.hist[-1]!==4096)throw Error("wide");
const threshold=[65n,344n],bit=1<<4;
if(maskAt(threshold)!==bit||bins.some(b=>gt(threshold,b.lo)&&b.mask===bit)||ed.some(e=>gt(threshold,e)&&maskAt(e)===bit))throw Error("threshold lower");
if(!xs.every((_,i)=>bins.some(b=>gt(threshold,b.lo)&&b.mask===1<<i)||ed.some(e=>!gt(e,threshold)&&maskAt(e)===1<<i)))throw Error("threshold upper");

```
