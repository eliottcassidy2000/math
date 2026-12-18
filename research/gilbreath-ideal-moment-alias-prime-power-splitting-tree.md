# The exact prime-power split tree of an ideal Gilbreath moment alias

**Status:** unconditional reconstruction theorem for ideal moment aliases. It applies to Littlewood's two verified consecutive-prime windows, not to the wall starting at 2.

[Littlewood's prime pair](https://github.com/eliottcassidy2000/math/blob/9908996095f7c2344b90e2ee7984b458b3bde94b/research/littlewood-gilbreath-two-moment-alias-on-actual-primes.md) has two equal integer moments on the free half-offset triples A=(24,27,40) and B=(22,30,39). [The independent wheel census](https://github.com/eliottcassidy2000/abstract-structures/blob/ff655ad608767fe745b3c4a6db1997ed6b0f524d/abstract-concepts/gilbreath-real-prime-collision-complete-wheel-ambiguity.md) lists the passing moduli and identifies a CRT mismatch. Here is the local mechanism at *every prime power*, for any ideal pair, without enumerating matches.

## One-number prediction on a whole residue tree

Let A,B be different integer multisets of cardinality n with matching power sums through n−1. Newton identities give P_A−P_B=C, a nonzero integer constant, where P_A is the monic root polynomial. Fix a prime p and let V=v_p(C). For a residue r mod p^k meeting A, define
```
W_k(r) = sum_(j=1)^k #{ a in A : a = r mod p^j }.
```
Count multiplicity. Set W_0=0 and start at the root. At every reached node the two sets have equal mass there. If W_k<V, their child histograms are identical. If W_k=V, their child **supports are disjoint**. The case W_k>V never occurs on a reached node. Recurse only into occupied matching children. In particular, the two whole histograms agree mod p^h iff W_(h−1)(r)<V for every occupied A-node at depth h−1. Thus the single valuation V and the tree of **one** input determine the exact first split depth on each branch. No sorted correspondence or higher moments are required.

**Proof.** At a reached node, all ancestor masses match by construction. Substitute T=r+p^k z. A factor from inside the node contributes p^k times X−(a−r)/p^k (with X=z). A factor outside contributes exactly p^{v_p(r−a)} times a polynomial reducing to a nonzero constant. The extracted power of p equals W_k, because each root contributes min(k,v_p(r−a)). Apply the same to B. The two normalized polynomials are integral, their difference is the constant C/p^{W_k}, and their reductions have positive degree equal to the common node mass, with the recorded child residues as roots. If W_k<V the reductions agree, so unique factorization over F_p matches all child multiplicities. If W_k=V the reductions differ by a nonzero constant and cannot share a root. Integrality rules out W_k>V. The whole-depth criterion follows because W increases along each occupied branch; any earlier split produces an occupied A descendant with W at least V. Each branch stops because its mass is always positive.

**Consequences.** The first splitting parent on each occupied A-branch has the same cumulative mass V. A complete census can therefore infer v_p(C) from just one branched comparison plus A's ancestry. For V>0 the full histograms are guaranteed equal through depth ceil(V/n). The guarantee is sharp: dilate an ideal pair with p not dividing its original C by p^d; then V=nd and the whole tree splits immediately after depth d. This is a multiplicity-weighted precision law, not a rule obtained by counting occupied bins. Joining unregistered reports at different primes is still a separate CRT matching problem.

## The actual prime example

Here |C|=180. Translated half-offsets are used, not the absolute prime residues. The node (m,r) records the parent whose children first separate.
```
p    V    splitting parents (modulus,residue; multiplicity)
2    2    (2,0;2), (4,3;1)
3    2    (3,0;2), (9,4;1)
5    1    (5,0;1), (5,2;1), (5,4;1)
7    0    (1,0;3)
```
At 2 the crowded even branch splits mod 4, while the odd branch lasts one more bit; the analogous crowding happens at 3. This explains why mod 4 loses the full alias despite 4 dividing 180. Complete first-level histograms at 2, 3 and 5 also do not guarantee a common correspondence across the primes, just as the separate mod-5 and mod-6 reports do not guarantee the mod-30 report. The prime pair changes the apex from 7 to 4; neither window is anchored at 2.

## Archive draws and transfer limits

- [March Pfaffian determinant identity](https://github.com/eliottcassidy2000/math/blob/944fe0536fbcf85ddb5d2b540c837811ed286e22/01-canon/theorems/THM-174-pfaffian-determinant-identity.md): a tournament rank-one perturbation reduces determinant information to its marked pairing. Here the marked child mass is what survives a constant polynomial perturbation. Skew symmetry gives no prime matching theorem; it suggested doing the rank reduction before using residues.
- [July self-line tiling atlas, exact census](https://github.com/eliottcassidy2000/math/blob/d089e52f4a59b9cff95d02e8b1b45df58dde76c0/05-knowledge/results/selfline_sequence_atlas_kps_S128c15.out): fixed-class mass and a named quasi-fixed line are not interchangeable. This motivates counting roots with multiplicity rather than just occupied classes. It supplies no factorization identity.
- [November aliquot–Mahler exponent sieve](https://github.com/eliottcassidy2000/math/blob/52e108f2aff6e97eb3e2ee158f2fb4073dc1ad8f/05-knowledge/results/aliquot_mahler_exponent_sieve_20261130/README.md): carries on a specified dynamical family depend on a nested residue path. The shared mechanism is a first separating digit; the valuation of a constant polynomial difference is specific to ideal moment pairs.
- [December book–Prouhet dictionary](https://github.com/eliottcassidy2000/math/blob/b326b29cec21a6a97ca85d311cd5b0c58dc959ac/05-knowledge/results/littlewood_erdos1033_600_prouhet_tarry_escott_shared_part_20261212.md) provides the constant-coefficient family but not a local lifting rule. The [abstract observation card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) supplied the distinction between independent views and a common matching. [One-center Hasse reads](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) retain multiplicity by a different mechanism: a formal derivative at a prescribed point, not a joint permutation of roots.

## Exact replay

Checks the residual split rule recursively at eight primes for four moment pairs, including the actual prime pair.
```js
const cases=[
 [[24,27,40],[22,30,39]],
 [[6,21,25],[7,18,27]],
 [[13,19,26,32],[14,17,28,31]],
 [[732,1966,2154,2920],[748,1818,2328,2878]]
];
const mod=(a,m)=>((a%m)+m)%m;
function check(A,B,p){
 const C=A.reduce((x,a)=>x*BigInt(B[0]-a),1n);
 let u=C, V=0;while(u%BigInt(p)===0n){u/=BigInt(p);V++;}
 for(const a of A){
  if(B.reduce((x,b)=>x*BigInt(a-b),1n)!==-C)throw Error("nonconstant");
 }
 const F=[];
 function walk(r,m,W){
  const a=A.filter(x=>mod(x,m)===r),b=B.filter(x=>mod(x,m)===r);
  if(!a.length||a.length!==b.length)throw Error("entered a split branch");
  const ha=Array(p).fill(0), hb=ha.slice();
  for(const x of a)ha[(mod(x,p*m)-r)/m]++;
  for(const x of b)hb[(mod(x,p*m)-r)/m]++;
  if(W>V|| (W===V?ha.some((x,j)=>x&&hb[j]):ha.some((x,j)=>x!==hb[j])))throw Error("wrong split");
  if(W===V){F.push([m,r,a.length]);return;}
  for(let j=0;j<p;j++)if(ha[j])walk(r+j*m,p*m,W+ha[j]);
 }
 walk(0,1,0);
 return {C:String(C<0n?-C:C),V,F};
}
for(const [A,B] of cases){
 for(let j=1;j<A.length;j++){
 const S=(X)=>X.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
 if(S(A)!==S(B))throw Error("moments");
 }
 for(const p of [2,3,5,7,11,13,17,19])check(A,B,p);
}
const [[A,B]]=cases;
console.log(JSON.stringify([2,3,5,7].map(p=>[p,check(A,B,p)])));
```

## Beyond ideal pairs: the Hasse bound on mixed children

If only r<n−1 moments match, the difference D=P_A−P_B has degree at most n−r−1. At any occupied node whose masses agree along its ancestry, normalize exactly as above. The residual difference is the reduction of p^(−W_k)D(r_0+p^k Z), where r_0 is the residue representative. If that residual polynomial is zero the child histograms coincide. Otherwise, if its degree is s, the two child histograms share at most s roots **counted with common multiplicities**. Indeed the product of the shared linear factors, with minimum multiplicities, divides both reductions and hence their difference. In particular a node of mass greater than n−r−1 cannot have identical child histograms when a nonzero residual appears. Unlike the ideal case, some children can share roots at the first leak, and if the node mass is small the test does not predict the distribution beyond this bound. The degree ceiling is sharp without other constraints, by putting a common degree-s factor into P_A and P_B and using an ideal pair for the remaining roots.

In Hasse notation the residual coefficients are exactly p^(k j−W_k)D^[j](r_0), reduced modulo p (the products are integral even when the exponent in this notation is negative). Thus the active tests are the orders j for which v_p(D^[j](r_0))+kj=W_k. This is a direct link to the one-center Witt observer: its Hasse jets are formal chart reads, whereas here the same expansion measures overlap of child root multisets. Neither gives a prime distribution bound. Nor does a tested apex budget on a strict chamber imply that an ideal integer moment pair exists at a particular width.

## The later actual width-seven pair

[Heraclitus's starts 1,594,307,983 and 2,323,424,293](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md) independently pass trial division of both full intervals. Free half-offsets are (15,18,29,32) and (14,20,27,33), with |C|=1080. All frontier blocks are singletons, at depth 2 for p=2 and p=3, and at depth 1 for p=5. Other primes have V=0. In particular the local matching at each of the three active primes is unique. The complete equal-histogram modulus list is 1,2,3,4,5,9: a modulus must divide 1080 by the polynomial identity, cannot exceed 18 (the largest cross difference), and the remaining possibilities are tested by sorting the four residues. In particular mod 4, mod 9 and mod 5 pass individually, but no product of two passes.

The [split-frontier matching loss](https://github.com/eliottcassidy2000/abstract-structures/blob/3926be886a30ae1792bfda1a23f3bc727d70c895/abstract-concepts/gilbreath-ideal-moment-split-frontier-matching-loss.md) now has a second actual-prime benchmark: the separate optimal total valuations are (8,8,4), so the separate product is 2^8·3^8·5^4. The best *one* bijection pairs the A rows with B columns (3,4,1,2) in sorted order, giving distances (12,15,15,12) and product 32400. It uniquely maximizes product among the 24 bijections; the second largest is 29160. The lost factor is **32400**. Each distance here has no other prime divisor, by divisibility of every cross distance into 1080. This measures a coherence failure of actual prime windows, not an upper bound for their apices or a result about the wall.

```js
const A=[15,18,29,32], B=[14,20,27,33], rows=[];
function walk(ix, left, product){
 if(!left.length){rows.push([product,ix]);return;}
 for(const j of left)
  walk(ix+String(j+1),left.filter(i=>i!==j),product*Math.abs(A[ix.length]-B[j]));
}
walk("",[0,1,2,3],1);
rows.sort((a,b)=>b[0]-a[0]);
if(String(rows[0])!=="32400,3412"||rows[1][0]!==29160)throw Error("matching");
const hist=(S,m)=>S.map(x=>x%m).sort((a,b)=>a-b).join();
const ok=Array.from({length:18},(_,i)=>i+1).filter(m=>hist(A,m)===hist(B,m));
if(String(ok)!=="1,2,3,4,5,9")throw Error("wheel");
```
