# Hall's exact wheel criterion for separated polynomial tracks

Extend [the two-offset quartic criterion](https://github.com/eliottcassidy2000/math/blob/133abadba59e1f3a6d04a90c662dad8c4177b772/research/gilbreath-quartic-checkpoint-two-offset-wheel-criterion.md). Let F be an integer polynomial, D a fixed finite offset palette, and P a fixed finite prime bank. For the first theorem suppose the offsets are pairwise different modulo *each* p∈P. Put M_p=F_p minus the image of F mod p.

**Exact Hall condition.** The bank has a simultaneous checkpoint for every integer intercept b iff for every nonempty subset T⊂D,
```
#{p in P : no translate of −T mod p lies in M_p} ≥ |T|.
```
For fixed b, make a bipartite graph between offsets and primes, with an edge when −b−d is in the image at p. A prime can kill at most one track at a single checkpoint because the offsets are distinct modulo p. Thus simultaneous killing is exactly a matching covering D, by CRT on the index after choosing one root at each matched prime. For a subset T, the prime p is in the Hall neighborhood for every b iff no translate of −T lies in M_p. At all other primes choose b locally to make T miss, independently by CRT on the intercept. The minimum size of the neighborhood over b is therefore exactly the displayed left-hand side, proving necessity and sufficiency. The all-b quantifier commutes with the all-T quantifier; it does not commute with choosing one fixed preferred matching. When offsets collide, a prime can cover a whole residue class of tracks at once; the Hall statement then needs replacement by a grouped cover, not by adding parallel prime vertices.

## Two sharp finite rails for F(j)=j⁴+3j

For D={0,2,4}, the **smallest period of an intercept-uniform odd-prime bank is 105**. Every odd prime kills at most one track. Thus at least three distinct odd primes are required. At 3 and 5 the missing sets are singletons; at 7 it is empty. Hall follows: the singleton test always uses 7, and both singleton-missing primes are guaranteed neighbors of any T of size two or three. Within this bank the exact worst survival stretch is **69 consecutive checkpoints**. At intercept b≡2 mod 105, the simultaneous kills are j≡26,54,61 mod 105, and there are 69 surviving checkpoints between 61 and the next 26. The maximum over intercepts is 69. If the parity wheel is relevant, choose b odd in that class; F(j) is even for every integer j.

For D={0,2,4,6}, the smallest period of an intercept-uniform odd-prime bank is **1155**. With at most three primes, a collision between tracks is only possible at 3, on offsets 0 and 6. Choose the intercept so that this duplicated class misses the image mod 3. The other two primes each kill at most one, and mod 3 at most one of the remaining singletons can be killed, so three primes cannot stop all four. Four primes with the smallest product are {3,5,7,11}; an exact grouped-cover census checks that every intercept has a kill. The maximum surviving stretch in this bank is **1154**: intercept b≡118 mod 1155 has precisely one kill at j≡207. Again one may choose an odd lift of b. These are sharp within the stated banks, not a claim that adding more or different primes cannot reduce the checkpoint horizon.

```js
function wheel(P,D){
 const m=P.reduce((x,y)=>x*y,1);
 const F=Array.from({length:m},(_,j)=>(j**4+3*j)%m);
 let lo=Infinity,hi=-1,W=[];
 for(let b=0;b<m;b++){
  const T=[];for(let j=0;j<m;j++)
   if(D.every(d=>P.some(p=>(F[j]+b+d)%p===0)))T.push(j);
  lo=Math.min(lo,T.length);
  const g=T.length?Math.max(...T.map((j,k)=>
   ((T[(k+1)%T.length]-j+m)%m||m)-1)):Infinity;
  if(g>hi){hi=g;W=[];}if(g===hi)W.push([b,T]);
 }
 return {m,lo,hi,W};
}
const a=wheel([3,5,7],[0,2,4]),b=wheel([3,5,7,11],[0,2,4,6]);
if(a.m!==105||a.lo!==3||a.hi!==69||
   JSON.stringify(a.W[0])!=="[2,[26,54,61]]"||
   b.m!==1155||b.lo!==1||b.hi!==1154||
   JSON.stringify(b.W[0])!=="[118,[207]]")throw Error("checkpoint census");
```

The underlying comparison is between a portfolio of marginal checkpoints and a common marked gluing. The exact wheel cap applies when the putative prime values exceed its sieving primes; no surviving checkpoint is claimed to be prime and no actual Gilbreath wall is identified with this polynomial rail.
