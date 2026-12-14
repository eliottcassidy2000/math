# Exact donor colors and Hamiltonian cycle factors in a delayed signed Schur tower

The [finite-band theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/cad51cafa49407cd1ea4b5223039965e245ba425) says that signed absorption across a gap ≥s is impossible, where s=v_p(2^ord_p(2)−1). The [independent exact 3511 calculation](https://github.com/eliottcassidy2000/math/commit/75cf1011ebcba36202576247fa6d2bf957895259) found that every distinct upper pair can absorb any adjacent donor at delay two. Here is the full edge-color dictionary, at **every** delay and gap for index-two primes. It prices the number of disjoint eligible pairs for a given donor phase; it does not optimize a packing across all levels simultaneously.

## Classification

Assume ord_p(2)=(p−1)/2 is odd. At height k (additive order p^k), set ell=min(k,s). The sign quotient is the unit group modulo p^ell divided by the Teichmüller subgroup μ_(p−1): the doubling subgroup projects onto the squares modulo p and has no principal-unit part at precision ell, and adjoining −1 covers the other half. Label a signed orbit by x mod p^(ell−1) using the representative 1+px. In what follows a signed triple may be rearranged using a negation to make its lower term the sum of the two upper terms.

Fix gap r≥1 and a donor at height k−r. If r≥ell no two distinct upper signed orbits can absorb it. Otherwise let v be the donor's phase reduced modulo p^(ell−r−1). Then exactly the upper pairs {x,y} with
```
x-y belongs to p^(r-1) (1+pv) · μ_(p−1) modulo p^(ell−1)
```
can absorb the donor. The roots of unity in this expression are taken at precision ell−r. This is both a test for a single pair and a classification of all donor aliases.

**Proof.** In an upper-coordinate representation the donor is p^r Z with Z a unit at height k−r. The upper inputs must have opposite leading residues. At precision ell they are therefore u(1+px), −u(1+py) with the **same** Teichmüller multiplier u, by uniqueness of the Teichmüller lift. Their sum is pu(x−y). Thus if r≥ell the phases coincide. Otherwise division gives exactly the displayed test, since the donor phase at precision ell−r is v. Conversely choose the multiplier to satisfy that congruence, choose one upper representative in its orbit, and subtract it from the literal donor p^rZ to obtain the second. Its reduction certifies its orbit at level k. There is no assumption that the lower layer has stabilized.

## Consequences

For a fixed gap the truncated colors partition **all** upper edges whose difference has valuation r−1. For one color the eligible-pair graph has p^(r−1) connected components, the residue classes modulo p^(r−1). In each component every allowed step generates an additive cycle of length p^(ell−r). Steps up to sign give exactly (p−1)/2 edge-disjoint Hamiltonian cycles in that component, which account for all its edges. In particular the maximum number of disjoint upper pairs eligible for this one donor color is exactly
```
(p^(ell-1) - p^(r-1))/2.
```
The bound is componentwise parity, attained by alternating edges of one cycle. Any collection of lower labels sharing the one truncated color can all be assigned distinct pairs up to this capacity. Different colors use disjoint edge sets, but can still compete for the same vertices. Two different full donor labels are indistinguishable to the upper pair precisely when their phases agree after truncation; each truncated color corresponds to p^(min(k−r,s)−ell+r) full labels.

At delay two, r=1 and ell=2 give the complete graph on p phases and just one donor color. At delay one there are no nonzero gaps. Thus the [immediate-growth sign obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03) and the adjacent move at 3511 are the two smallest cases of the same phase geometry. The number-theoretic input at 3511 is the [computed doubling order](https://cs.uwaterloo.ca/journals/JIS/VOL26/Klaska/klaska6.pdf) and the checked delay in the replay.

## Replay

The first part independently checks the known 3511 counts through depth eight by absorbing at most two carried phases into the next row and tiling the rest by arithmetic triples. The second part checks the edge-color partition and cycle lengths in two synthetic phase rings, explicitly not claiming those primes have the synthetic delays.
```js
const p=3511n, h=1755n;
const mod=(x,n)=>(x%n+n)%n;
function pow(b,e,m){let a=1n;for(;e;e>>=1n,b=b*b%m)if(e&1n)a=a*b%m;return a;}
if(pow(2n,h,p**3n)!==1n+1781n*p*p||[3n,5n,13n].some(q=>pow(2n,h/q,p)===1n))throw Error("order");
const phase=x=>mod(-(pow(x,p-1n,p*p)-1n)/p,p);
function construct(t){
 let last=[0n], rel=[];
 for(let k=2;k<=t;k++){
  const base=p**BigInt(k);
  const place=p**BigInt(t-k);
  for(let j=0;j<last.length;j++){
   const r=BigInt(2*j),s=r+1n,Z=1n+p*last[j];
   const a=mod(Z*pow(mod(r-s,p),p-2n,p),p);
   const unit=pow(a,p,p*p), x=unit*(1n+p*r)%base;
   const y=mod(p*Z-x,base);
   rel.push([x*place,y*place,p*Z*place]);
  }
  let r=BigInt(2*last.length);
  while(r+2n<p){
   rel.push([(1n+p*r)*place,(1n+p*(r+2n))*place,2n*(1n+p*(r+1n))*place]);
   r+=3n;
  }
  last=[];for(;r<p;r++)last.push(r);
 }
 return rel;
}
for(let t=1;t<=8;t++){
 const m=p**BigInt(t),seen=new Set, triples=construct(t);
 for(const [x,y,z] of triples){
  if(mod(x+y-z,m)!==0n)throw Error("Schur");
  for(let u of [x,y,z]){
   let k=t;while(u%p===0n){u/=p;k--;}
   const key=k+":"+(k===1?0n:phase(u));
   if(k<1||seen.has(key))throw Error("orbit overlap");
   seen.add(key);
  }
 }
 const W=1n+p*BigInt(t-1);
 if(BigInt(triples.length)!==W/3n)throw Error("not sharp");
 console.log(t,2*triples.length,Number(W%3n));
}

// A synthetic small phase ring tests the graph formula at all nonzero gaps.
// This does not assume an actual doubling delay four at p=7.
for(const [pp,L] of [[7n,4],[11n,3]]){
 const n=pp**BigInt(L-1), mu=[];
 for(let a=1n;a<pp;a++)mu.push(pow(a,pp**BigInt(L-1),n));
 for(let r=1;r<L;r++){
  const shift=pp**BigInt(r-1), M=n/shift;
  const C=new Map;
  for(let v=0n;v<M/pp;v++)for(const a of mu){
   const d=shift*mod((1n+pp*v)*a,M);
   if(C.has(d))throw Error("step colors overlap");
   C.set(d,v);
   const Q=M;
   if(mod(Q*d,n)!==0n||mod((Q/pp)*d,n)===0n)throw Error("wrong cycle length");
  }
  for(let d=1n;d<n;d++)
   if(C.has(d)!==(d%shift===0n&&d%(shift*pp)!==0n))throw Error("step colors incomplete");
 }
}

```
