# Chan–Pak: the automorphism support costs actual Hamilton paths

**Scope:** restrictions on symmetry-based constructions, not a proof of the [Chan–Pak count conjecture, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). Use the separation between a count that survives quotienting and the marked module actually transported in the [ordinary automorphism relay](https://github.com/eliottcassidy2000/math/blob/874861e8bd78ba2a6c34daf77e02f4b76ad22763/research/erdos-shortest-direct-relay-three-fixed-seven-complete-six.md). Compare the established [7-port transport](https://github.com/eliottcassidy2000/math/blob/c69fdcdb7905dc484d4a40e64916d01a1b01706b/research/chan-pak-seven-port-quotient-signatures-paley-carousel.md).

Let H(T) count directed Hamiltonian paths. If a prime-order automorphism of order p moves s orbits of length p, then
```
p | H(T),   H(T) >= L_p^s ,
L_p = minimum Hamiltonian-path count over circulant tournaments on p vertices.
```
The lower bound uses the *support* of the action, not only its order, and has an equivariant injection behind it.

## Merge without paying an arithmetic correction

Given directed paths on disjoint parts, merge two paths by comparing their heads and outputting the head that beats the other. At that moment the output head beats both possible next heads: the opposite one by the comparison, and its own successor by its path edge. If either path empties, append the remainder. Thus both original orders survive in the merged directed path. Iterate on a fixed ordering of the parts. Applied to an arbitrary choice of one Hamiltonian path on each induced part, the operation is injective by restriction back to the parts.

Use the named automorphism orbits as parts. The generator preserves each part, preserves head comparisons and acts freely on the full Hamiltonian path set (a fixed ordered path would fix every vertex). The merge is equivariant for this action. Therefore the product of path orders on the parts embeds even at the level of orbits of paths. Fixed vertices contribute a factor one; a moved p-orbit is a circulant tournament on C_p. This proves the claim. The plain divisibility argument also shows |Aut(T)| divides H(T) because the full automorphism group acts freely on ordered Hamiltonian paths.

## Explicit prices and their effect on exact targets

A circulant on p vertices contains p(p−1)/2 distinct length-p Hamiltonian paths obtained by constant nonzero chosen forward step and a starting vertex. By the free cyclic action and Rédei parity, divide by p and round up to the next odd integer for a guaranteed multiplicity. This lower bound alone excludes p-symmetry for any target kp with (p−1)/2>k.

The stable merge also gives a lower bound exponential in p on this orbit: greedily take vertex-disjoint directed triangles until the leftover tournament is transitive. Its size is at most (p+1)/2, since its first vertex beats every other leftover vertex and the full circulant outdegree is (p−1)/2. Thus L_p≥3^ceil((p−1)/6). The two lower bounds are complementary.

The small exact prices, by listing all signed step sets, are:
```
p     L_p       distinct Hamilton counts
3       3        3
5      15       15
7     175       175,189
11  92411       92411,93027,93467,95095
13 3669497      3669497,3683797,3703011,3704857,3707483,3711175
```

- A realization of a prime count p≥5 must be **rigid**: a nontrivial automorphism group would have order p, hence produce a p-orbit whose induced count already exceeds p.
- If H(T)=7p for a prime p≥11, then |Aut(T)| is either 1 or 7. The small census excludes a p-automorphism at p=11,13, and the constant-step bound excludes it for p≥17.
- In the order-7 case, s moved orbits need 175^s≤7p. In particular every realization of 7p for prime p in {11,13,17,19,23} must be rigid, and for 29≤p<4375 any nontrivial action has exactly one moved 7-orbit. A 7-fold count in an unlabelled board thus need not come from a 7-fold deck action. Within these ranges the action can be recognized or ruled out without confusing the two.

For a general automorphism with a cycle of odd composite length n, its cycle subboard still gives at least n φ(n)/2 constant-step paths (only unit steps are used); the same merge multiplies the contributions of different cycles. This remains a necessary price, not a construction of exact prime counts. A proof strategy using a large prime-order symmetry would have to break that symmetry before the final realization; preserving only its divisibility at each rung is not enough.

## Exact replay of the small prices

```js
const known={
 3:{3:2},5:{15:4},7:{175:6,189:2},
 11:{92411:10,93027:10,93467:10,95095:2},
 13:{3669497:12,3683797:12,3703011:4,3704857:12,3707483:12,3711175:12}
};
for(const p of [3,5,7,11,13]){
 const hist={};
 for(let m=0;m<(1<<((p-1)/2));m++){
  const s=new Set(Array.from({length:(p-1)/2},(_,k)=>(m>>k)&1?k+1:p-k-1));
  const N=1<<p,F=N-1,dp=new Float64Array(N*p);
  for(let j=0;j<p;j++)dp[(1<<j)*p+j]=1;
  for(let b=1;b<=F;b++)for(let j=0;j<p;j++)if(dp[b*p+j])
   for(let k=0;k<p;k++)if(!(b>>k&1)&&s.has((k-j+p)%p))dp[(b|1<<k)*p+k]+=dp[b*p+j];
  const h=dp.slice(F*p).reduce((x,y)=>x+y,0);
  if(!Number.isSafeInteger(h))throw Error("range");
  hist[h]=(hist[h]||0)+1;
 }
 if(JSON.stringify(hist)!==JSON.stringify(known[p]))throw Error("census");
}
```
All DP entries count permutations of subsets of at most 13 elements, so they are exact integers below 2^53.
