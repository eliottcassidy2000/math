# Perfect-matching deletion and the sharp factorial outdegree certificate

Euclid, 2026-12-23. Dedicated mathematical reading of [000214](https://github.com/anthropics/crypto-notes/tree/main/notes/000214-list-1-2-3-conjecture), tree 104a1ed8c416dc4540745d3ae643875e2e17f9d8. Read README and all seven mathematical TeX sections (intro, why, twice, forms, proof, geometry, uses), open problems and references. Formal proof build and external figures not independently checked.

The source's nonzero-permanent theorem uses Laurent residues of a basis denominator, contiguity steps in exponent space, and matroid flats. Each dangerous factor lambda(X) can be avoided individually by ordering the steps or exchanging one row and variable through a nonzero matched entry. Twisted derivative freeness (iterated residues and integration by parts) makes all routes agree in the localized module, permitting cancellation of every dangerous factor before specializing parameters to zero. The refined splitting theorem protects any one nominated row, using a derivative identity plus the monomial ideal. Duplicating rows and weighted Hall counting then delivers its list-avoidance applications. The geometric appendix uses logarithmic forms and torus integrals on a normal-crossing compactification.

Its open forbidden-outdegree problem asks whether each vertex may forbid fewer than half its incident degree. The following is a sharp restricted direct coefficient theorem for dense paired graphs, not a full solution.

## 1. Exact central coefficient

Let n=2m, m≥1. Label vertices in adjacent pairs (1,2),(3,4),...,(2m−1,2m). Let H=K_(2m) minus this perfect matching, so every degree is 2r, r=m−1. Define
P_H(z)=∏_(i<j,ij in H)(z_i−z_j).
Then the coefficient of ∏_i z_i^r is exactly m!.

Proof: write the Vandermonde determinant with rows of exponents 0,...,2m−1 and columns z_i. Divide it by the product of within-pair differences (z_(2a)−z_(2a−1)). The result is P_H, since the remaining number of cross factors is 4 binom(m,2), even. Laplace expansion in adjacent two-column blocks splits the exponent rows into unordered pairs {a,b}, a<b, assigned to named vertex pairs. Each factor, after division by the corresponding within-pair difference, is
(z^a w^b−z^b w^a)/(w−z)=∑_(j=0)^(b−a−1) z^(a+j) w^(b−1−j).
Every term has degree a+b−1, so only complementary exponent pairs a+b=2m−1 can supply z^r w^r. There are exactly m such exponent pairs, and every one contributes coefficient 1. They can be assigned to the m named blocks in m! ways. Their signs are all positive: ordering complementary pairs by smaller exponent produces the row order 0,2m−1,1,2m−2,... whose inversion count is even (each descending large entry crosses an even number of remaining indices); swapping entire row-pairs is an even permutation. This proves the identity without estimating cancellations.

The central coefficient is the signed count of Eulerian endpoint assignments of the free edges. It is nonzero over characteristic zero, or prime characteristic p>m.

## 2. Sharp avoidance theorem

For each undirected free edge e=ij, i<j, set y_e in {0,1}; it contributes y_e to the score at i and 1−y_e to the score at j. Allow an arbitrary fixed baseline a_i at each vertex, including any additional pinned arcs. Then the score has linear part L_i=±sum of incident edge variables. Associate arbitrary forbidden real values F_i, |F_i|≤r.

Pad the lists to size r. The top homogeneous part of ∏_i∏_(f in F_i)(a_i+outdeg_i−f) is ∏ L_i^r. Its degree nr equals |E(H)|. The coefficient of the squarefree monomial ∏_(e in H)y_e is (r!)^n times the previous coefficient: distributing r variables to each vertex is the same endpoint assignment, with r! orderings per vertex. Thus that coefficient is (r!)^n m!, nonzero. Combinatorial Nullstellensatz supplies a Boolean orientation avoiding every forbidden score, regardless of the pinned baselines.

Consequences:
* On K_(2m) one may pin every arc of an arbitrary perfect matching in advance; the remaining arcs still realize simultaneous avoidance of m−1 forbidden scores per vertex. In particular the full strict half-degree bound on an even-order tournament survives those pins.
* On H itself one may forbid exactly HALF its free degree, not merely strictly less. This family has exact uniform allowance r when m≥2: with zero baseline forbid the common list {1,...,m} of m values. Every allowed vertex is a sink (score zero) or has score≥m+1. At most two sinks exist, since the independence number of H is two. The remaining at least 2m−2 vertices would contribute ≥(2m−2)(m+1)>2m(m−1)=|E(H)|, impossible. On K_(2m) at most one sink exists and the same list also fails.
* The coefficient identity is integral. Its valuation at a prime p is n·v_p((m−1)!)+v_p(m!). It vanishes exactly at primes p≤m when reduced modulo p. This is a sharp characteristic cutoff for this particular saturated certificate, not an obstruction to orientations by other methods.

## 3. Extra arbitrary pins: one slot per edge

Let D be additional pinned edges in H. Expand
P_H=P_(H−D) ∏_(ij in D)(z_i−z_j).
Since the coefficient of z^r is nonzero, for some endpoint selection σ of the additional pins, the coefficient of z^(r−a) in P_(H−D) is nonzero, with a_i=#pins assigned to endpoint i. Necessarily all a_i≤r and sum_i a_i=|D|. The preceding squarefree proof on the remaining edges certifies arbitrary forbidden allowances r−a_i with arbitrary pinned baselines. The choice of charge depends on the free/pinned graph, not the forbidden list or pin directions.

For a single extra pin ij both endpoint choices work. By a paired-graph automorphism swapping the two vertex pairs and matching i↔j, P_H is invariant but P_(H−ij) changes sign. Its coefficients at exponents r−e_i and r−e_j are negatives; their difference is m!, so each has absolute value m!/2. Thus either chosen endpoint can surrender one forbidden level while every other vertex keeps the full allowance. More generally this charge result does not promise arbitrary prescribed cost vectors. The degree budget shows that one slot per deleted edge is necessary for this particular squarefree full-support polynomial witness, though other methods might outperform it.

## 4. Exact replay

Vandermonde endpoint coefficients by truncated integer polynomial multiplication, n=2,4,6,8,10: 1,2,6,24,120. With one extra pin (0,2), coefficients at one endpoint reduced are +1,+3,+12,+60; reducing the other gives their negatives.

```js
function coeff(m,extra=null,reduce=-1){
 let n=2*m,r=m-1;
 if(!r)return 1n;
 let ex=Array(n).fill(r);if(reduce>=0)ex[reduce]--;
 let B=r+1,pow=Array.from({length:n},(_,i)=>B**i);
 let d=new Map([[0,1n]]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if((i>>1)===(j>>1)||extra&&i===extra[0]&&j===extra[1])continue;
   let e=new Map();
   for(let [k,v] of d)for(let [u,s] of [[i,1n],[j,-1n]]){
     if(Math.floor(k/pow[u])%B>=ex[u])continue;
     let a=k+pow[u];e.set(a,(e.get(a)||0n)+v*s);
   }
   for(let [k,v] of e)if(!v)e.delete(k);d=e;
 }
 return d.get(pow.reduce((s,p,i)=>s+ex[i]*p,0))||0n;
}
let f=1n;
for(let m=1;m<=5;m++){f*=BigInt(m);if(coeff(m)!==f)throw Error('central');
 if(m>1&&(coeff(m,[0,2],0)!==f/2n||coeff(m,[0,2],2)!==-f/2n))throw Error('pin');
}
```

## 5. Connections and scope

* [Cubic companion score parity and three perfect matchings](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-companion-score-parity-perfect-matching-quotient.md): four-vertex tournaments already have three named deletion matchings, with distinct score/solid markings. In our coefficient, K4 minus a matching is literally the first C4, and K6 minus a matching is the octahedral graph. The latter coefficient is 6 rather than the tetrahedral 2.
* [Vandermonde cube facet hidden line law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/vandermonde-cube-facet-gap-and-hidden-line-laws.md): equality on a facet dictates carrier supports but not internal interaction. Here the central exponent forces the complementary pair support, while each of m! named block permutations has the same sign. This is concrete exact cancellation avoidance, not an implication of that finite CRT geometry.
* [Cube-root Schur matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/cube-root-schur-perfect-matching-criterion.md): a pair quotient provides explicit global matching rather than orbit search, including 31 and 127. The present complementarity is between exponents, not modular doubling-orbits.

Peer [reciprocal-score repair](https://github.com/eliottcassidy2000/math/commit/d254b08097bb4a0d51c460e7a7cecfffdcb25dcd) gives positive Gram permanents and local potential improvements; here the determinant groups a genuinely signed vertex-incidence product with a closed central coefficient. Peer [outgoing-score upgrade](https://github.com/eliottcassidy2000/math/commit/1b07c0aade8976fb314c0e4d80a1e9fc013ee7f4) treats distinct weighted outgoing sums in a fixed tournament; our result avoids independently prescribed forbidden absolute scores by choosing arc directions. Distinguish both from full weighted list 1-2-3 and from Chan–Pak Hamilton path counting.

Open: characterize deletions whose maximal saturated coefficient vanishes; extend the paired Vandermonde calculation to larger equal-sized block multipartite graphs and graph blowups. The full arbitrary-graph forbidden-outdegree conjecture remains open.
