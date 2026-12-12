# Pivot repair with exchangeable blocks and affine frames

December 12, 2026. **Proved finite comparison result.** Recovering the weighted output of a skew pivot from its mod-3 board requires resolving a possible erased rectangle; it does not recover the original pivot cut. We compute the price of forgetting names of equal port blocks, and identify all relabelings supported by the cyclic field bank.

## Setup and known endpoints

Let V=F₂^E, E=binom(n,2), record changes of weighted arc signs against a reference orientation. [Heraclitus's mod-3 theorem](https://github.com/eliottcassidy2000/math/commit/b6c08be5c659e2a5fd712ba25d6839060093c9b9) shows that the possible nonzero differences are precisely the complete rectangles K_(A,B) between disjoint nonempty shores. A fixed linear bank repairs all boards iff its kernel K contains no such rectangle. The bank can transport its syndrome under every allowed relabeling iff K is invariant under their action permuting edge coordinates. For actual sign bits, the chosen reference adds a known affine offset and does not change the kernel condition.

[Lagrange](https://github.com/eliottcassidy2000/math/commit/1ca0bc3ca68ff039fd48748256d7bb438475147c) and Parmenides found the n−1-bit fixed-frame bank: use a basis and its sum as port labels u_i in F_(2^(n−1)), then label edge ij by u_i u_j. The rectangle syndrome is the product of two nonzero proper-subset sums. The star lower bound is n−1, as every nonzero substar is a rectangle. Under full S_n equivariance the cost instead is E−1 for n≥3.

For individually **named** blocks, use [Lagrange's concurrent theorem](https://github.com/eliottcassidy2000/math/commit/5de1c4702bc0d53e2ab8a171eb50379969146b4c). If there are k≥2 blocks, c nonsingleton, the cost is E−binom(k,2)−c+k−1. The key fact is that swapping two ports in a block sends any kernel vector x to another whose difference from x is a rectangle or zero. Therefore every kernel vector is constant on edge types of the partition. The only rectangles constant on these types are whole-block rectangles and the isolated edge in any block of size two. If a block meets both shores, its internal edge type cannot be constant except for size two; and then every exterior vertex in the support would distinguish its two ports. If no block meets both shores, the rectangle is a union of whole blocks.

## Exchangeable equal blocks

Partition the n=kb ports into k blocks of equal size b≥2. Allow arbitrary relabelings within blocks **and arbitrary permutations of the blocks**. For k≥3 the sharp cost is
```text
E − (k+1).
```
For k=2 it is E−2. For k=1 use the full relabeling answer (one bit if b=2, E−1 otherwise). For example with eight ports arranged in four pairs the fixed frame costs seven bits; the named-pair frame costs 21; the exchangeable-pair frame costs 23; a fully unmarked frame costs 27.

To prove the new bounds, every kernel vector is still constant within edge types. Write it as (d,x), where d∈F₂^k is the vector on internal edges of each block and x∈F₂^binom(k,2) is the cross-block bit vector. In the subspace of K with d=0, exchanging two blocks acts on x as a port transposition at the compressed level. The difference is a whole-block rectangle unless zero. So these x are constant across all cross-block pairs. For k≥3 this gives at most one dimension, and the image of d has dimension at most k. For k=2 even the constant nonzero cross bit is a rectangle, so the upper bound on dim K is two.

For k≥3 the bound is attained by
```text
K = { (d, δd + c·1) : d∈F₂^k, c∈F₂ },
(δd)_ij = d_i + d_j.
```
This is invariant. If d=0 its only nonzero vector is the complete cross-block graph, which contains a triangle on three different blocks. To be a forbidden rectangle when d≠0 it would have to be a single internal edge in a two-port block. This would require d=e_i and δd+c·1=0. Neither the compressed star δe_i nor its complement vanishes when k≥3. For k=2 drop c but keep the cut term; the internal singleton coordinate then forces a nonzero cross bit, eliminating the same obstruction. This explicit coupling is needed for two-port blocks; freely dropping each internal coordinate would erase individual rectangles.

## A full affine frame can cost nothing at selected prime orders

[Heraclitus's cyclic construction](https://github.com/eliottcassidy2000/math/commit/e19ba5cc9a921ebcdf0987e786741125c4896200) uses an odd prime p with ord_p(2)=p−1. Take ζ of order p in K=F_(2^(p−1)). The port labels ζ^i, i∈F_p, have only the all-ports binary dependence because their minimal polynomial is 1+X+⋯+X^(p−1). Edge labels ζ^(i+j) thus detect every rectangle in p−1 bits. Cyclic rotation scales the syndrome.

In fact the **entire affine group** i↦a+bi with b≠0 transports this same bank with no additional bits. Write b=2^q mod p. Its action on the field syndrome is, up to the known reference offset,
```text
s ↦ ζ^(2a) · s^(2^q).
```
In particular reflection is Frobenius to the power (p−1)/2 in the *auxiliary characteristic-two field*. This does not identify it with arithmetic Frobenius for the characteristic-three board or with global descent.

The affine group is **the full group preserving the kernel of this particular bank**. Equality of two edge labels is exactly equality of the two endpoint sums mod p. Preserving the kernel must preserve these equalities. For p≥5 fix a nonzero h. Compare the edges {x+h,y} and {x,y+h} whenever y≠x±h. Their sums are equal, so for a kernel-preserving permutation g the increments g(x+h)−g(x) and g(y+h)−g(y) coincide. Taking y=x+2h is allowed, and repeated steps of 2h traverse F_p. All increments at h are therefore constant; h=1 gives an affine g. At p=3 all permutations are affine. This maximality concerns this bank, not every possible optimal bank.

## Exact replay

Node or browser JavaScript, wrapped as a function. Checks 920,644 rectangle/partition cases (including the named-block control), the exchangeable kernel on every invariant rectangle for tested equal blocks through n=8, and all affine multipliers on the edge labels at p=3,5,11,13. The small equality-of-sums permutation test gives group sizes 6,20,42 at p=3,5,7; p=7 is a test of the restricted-sum condition only, not of the primitive-order field construction.

```js
function check(ok,msg){if(!ok)throw Error(msg);}
const all=n=>Array.from({length:n},(_,i)=>i);
const comps=n=>n?all(n).flatMap(i=>comps(n-i-1).map(C=>[i+1,...C])):[[]];
const pair=n=>all(n).flatMap(i=>all(n).slice(i+1).map(j=>[i,j]));
const poly=[0,3,7,11,19,37,67,131,283];
function mul(a,b,d,p){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>d)a^=p;}return c;}
function rank(labels){const piv=[];let r=0;for(let a of labels){for(let i=31;i>=0;i--)if(a>>>i&1){if(!piv[i]){piv[i]=a;r++;break;}a^=piv[i];}}return r;}
let shapes=0,rectangles=0,invariant=0,exchange=0,dih=0,dihSubsets=0,affine=0;
for(let n=2;n<=8;n++)for(const sz of comps(n)){
 const k=sz.length,B=sz.flatMap((s,i)=>Array(s).fill(i)),E=pair(n),types=[],orbit=[];
 for(const [i,j] of E){
  const p=B[i]*k+B[j];if(!types.includes(p))types.push(p);orbit.push(types.indexOf(p));
 }
 const labels=types.map(t=>{
  const u=Math.floor(t/k),v=t%k;
  if(u===v)return sz[u]===2?1:0;
  const d=k-1,p=poly[d],f=x=>x===d?(1<<d)-1:1<<x;
  return mul(f(u),f(v),d,p);
 });
 check(rank(labels)===Math.max(k-1,Number(sz.includes(2))),"marked rank");shapes++;
 for(let A=1;A<(1<<n)-1;A++)for(let C=((1<<n)-1)^A;C;C=(C-1)&(((1<<n)-1)^A)){
  const x=Array(types.length).fill(-1);let ok=true;
  for(let e=0;e<E.length;e++){const [i,j]=E[e],v=(((A>>i&1)&&(C>>j&1))||((C>>i&1)&&(A>>j&1)))?1:0,t=orbit[e];if(x[t]>=0&&x[t]!==v){ok=false;break}x[t]=v;}
  if(ok){
   check(x.reduce((r,v,i)=>v?r^labels[i]:r,0)!==0,"marked rectangle");invariant++;
   if(sz[0]>=2&&sz.every(t=>t===sz[0])){
    const d=all(k).map(i=>x[types.indexOf(i*k+i)]);
    for(const c of (k>=3?[0,1]:[0])){
     if(k===1&&sz[0]===2)continue;
     const cand=types.map(t=>{const u=Math.floor(t/k),v=t%k;return u===v?d[u]:d[u]^d[v]^c});
     check(cand.join()!==x.join(),"exchange rectangle");exchange++;
    }
   }
  }
  rectangles++;
 }
}
for(const p of [3,5,11,13]){
 const d=p-1,f=(1<<p)-1;let phase=1;for(let i=1;i<d;i++){phase=phase*2%p;check(phase!==1,"order");}
 const u=[1];for(let i=1;i<p;i++)u.push(mul(u.at(-1),2,d,f));
 for(let A=1;A<(1<<p)-1;A++){
  let x=0;for(let i=0;i<p;i++)if(A>>i&1)x^=u[i];check(x!==0,"simplex");dihSubsets++;
 }
 for(const [i,j] of pair(p)){
  const h=mul(u[i],u[j],d,f),r=mul(u[(i+1)%p],u[(j+1)%p],d,f);
  let q=h;for(let k=0;k<d/2;k++)q=mul(q,q,d,f);
  check(r===mul(h,mul(2,2,d,f),d,f)&&q===mul(u[(p-i)%p],u[(p-j)%p],d,f),"dihedral");
  dih++;
  let b=1,v=h;for(let t=0;t<d;t++){
   check(v===mul(u[b*i%p],u[b*j%p],d,f),'affine multiplier');
   affine++;b=b*2%p;v=mul(v,v,d,f);
  }
 }
}
function perms(A){if(!A.length)return [[]];return A.flatMap(a=>perms(A.filter(x=>x!==a)).map(t=>[a,...t]));}
let groups=[];
for(const p of [3,5,7]){
 let q=0;
 for(const g of perms(all(p))){
  const P=pair(p),idx=new Map;let ok=true;
  for(const [i,j] of P){const s=(i+j)%p,v=(g[i]+g[j])%p;if(idx.has(s)&&idx.get(s)!==v){ok=false;break;}idx.set(s,v);}
  if(ok)q++;
 }
 check(q===p*(p-1),'maximal affine');groups.push(q);
}
return {shapes,rectangles,invariant,exchange,dih,dihSubsets,affine,groups};
```
