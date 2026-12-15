# F=U+S on the ten Petersen addresses: the exact cost of honoring divisor complement

The [divisor-coordinate atlas](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md) defines F as the number of proper nontrivial divisors, U as the number that are prime, and S as the number that are squarefree. At N=p²qr, F=10, U=3, S=7. The arithmetic equality is (F=S+U), with a **tagged** U: the three primes already lie in S and their tags can be placed at the three nonsquarefree divisors by ℓ↦p·lcm(p,ℓ). This note asks for a specific geometric bridge, not any bijection of two ten-element sets.

Require the exchange Q of q,r to be an actual automorphism of Petersen KG(5,2); retain the divisor complement C(d)=N/d as a marked involution on its vertices. The best possible chart preserves **11 of the 15 disjointness edges** under C. Thus exactly four edges must be added to adjoin the full C-image without dropping original edges. Q remains an automorphism of that 19-edge enlarged graph. Over the 18 possible transported complement actions with Q fixed, the edge-overlap histogram is **3:6, 7:9, 11:3** (overlap: number of actions).

## Exhausting the marked actions

In the divisor atlas Q has four fixed points, C none, and CQ has exactly two. In KG(5,2) the automorphisms are the permutations of the five base labels: the five independent sets of size four are exactly the four-duad stars. Indeed if a pairwise-intersecting family of duads contains {a,b},{a,c} and an edge missing a, that edge must be {b,c}, after which no fourth is possible. An automorphism therefore permutes the five stars and each vertex is recovered by its two stars. The unique involution type with four fixed duads is a transposition, take (01).

Its fixed points are 01,23,24,34. On these a commuting fixed-point-free complement must pair them in one of three ways. The other six vertices are the three Q-pairs through 2,3,4. The complement fixes exactly one of these Q-pairs setwise, reversing it: this gives the two fixed points of CQ. It exchanges the remaining two pairs by one of two alignments. Thus 3·3·2=18 actions. Conversely each action has the same marked orbit structure as the original divisor action: two size-two C-pairs with Q fixed, one size-two pair where C=Q, and one regular four-orbit. A Q,C-equivariant bijection with the divisor box therefore exists for each tested action.

For an optimum chart one may use
```
p 01, pqr 23, p² 24, qr 34, pq 04, pr 14,
q 02, r 12, p²r 13, p²q 03 .
```
The original edges missed by its C-image are 01–24, 01–34, 23–04, 23–14. They are replaced by four distinct edges, so the invariant closure has exactly 19. Direct replay of all 18 maps gives the histogram:
```js
const V=Array.from({length:32},(_,x)=>x).filter(x=>x.toString(2).replace(/0/g,"").length===2);
const Q=x=>(x&28)|((x&1)*2)|((x&2)/2);
const F=V.filter(x=>Q(x)===x), M=V.filter(x=>x<Q(x)), hist={};
for(let j=1;j<=3;j++) {
 const C={}; C[F[0]]=F[j]; C[F[j]]=F[0];
 const [a,b]=F.filter((_,i)=>i!==0&&i!==j); C[a]=b; C[b]=a;
 for(const c of M) {
  C[c]=Q(c); C[Q(c)]=c; const [s,t]=M.filter(v=>v!==c);
  for(const flip of [0,1]) {
   const w=flip?Q(t):t; C[s]=w; C[w]=s; C[Q(s)]=Q(w); C[Q(w)]=Q(s);
   let kept=0;
   for(const x of V)for(const y of V)if(x<y&&!(x&y)&&!(C[x]&C[y]))kept++;
   hist[kept]=(hist[kept]??0)+1;
  }
 }
}
if(JSON.stringify(hist)!=='{"3":6,"7":9,"11":3}')throw Error(JSON.stringify(hist));
```

The [six-guard cost](https://github.com/eliottcassidy2000/math/blob/94ecbf37081fc05051883b0a649203d2ada1726d/research/paley-nine-joint-seams-and-six-comparison-guard-budgets.md) is a different restricted comparison: there extra edges enforce connectivity simultaneously rather than covariance under an arithmetic involution. The [64 pentagon sign choices](https://github.com/eliottcassidy2000/math/blob/c52332a61cc3e28500e633a2ab5d11b58a4c409a/research/petersen-pentagon-transversal-smith-all-64-cases.md) likewise separate marked choices from invariance. The bridge is the explicitly priced edge break, not an identification of divisibility and graph adjacency or a Fermat prime exclusion.
