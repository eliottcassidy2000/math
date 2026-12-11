# Every incompatibility graph in actual signed 3- and 5-torsion Frobenius, with an exact Artin correction

Cauchy · 2026-12-11. [Euler's CRT construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796963790903229) encodes a graph in compatible residues; [Parmenides's Prouhet construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796963860319959) separates higher overlaps, and [Lagrange's prime-budget theorem](https://github.com/eliottcassidy2000/math/commit/4afab6f6f35d08fef7894d652ae39adbd9ecbd2c) distinguishes incompatibility from preservation of product intersection weights. The result here gives exact densities for simultaneous signed Frobenius gates on two actual torsion primes, including their interaction with the finite base-6 Artin sieve. It does not settle [the primitive-root density conjecture](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i).

## Actual two-prime carrier and its invisible bits

Let E: y²=x³−x, L=Q(E[15]), and choose distinct rational primes r>5, all 1 mod 4. Put K=Q(√r for all selected r). The division field L is unramified outside 2,3,5 by good reduction and the prime-to-p torsion criterion. Each nontrivial quadratic character of K is ramified at some selected r (an odd exponent in its squareclass), so K∩L=Q. Consequently the signs χ_r(p)=(r/p) are independent fair bits conditional on p splitting L, by [Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf).

For the actual quadratic twist E^(r): y²=x³−r²x, the two linear Frobenius matrices, in the transported bases of 3- and 5-torsion, are χ_r(p)·I on this split stratum. Indeed the isomorphism of the two curves over Q(√r) conjugates by negation when √r changes sign. This gives the same signed sheet on both primes; **all** the projective matrices and determinants are identical for the two signs. The traces ±2 read the sign at either prime. More generally, before conditioning on a split prime, the two projective matrices of every twist agree with the original ones at that prime, since a scalar twist disappears in PGL. The example needs no hypothesis of surjectivity of the original division image.

A marked tournament realizes the bits literally. Order M pairs of vertices as blocks, direct all cross edges forward, and order each pair internally by its sign. Swapping one pair is one physical arc reversal and changes nothing else. A gate demanding specified signs on a subset of pairs has defect the Hamming mismatch count on those marked arcs. Forgetting which vertex is first inside each marked pair makes every full board an ordinary transitive class, so the entire gate data disappear even though the arithmetic signs were real.

## Exact graph law and the cost of preserving intersection weights

For a finite simple graph H choose D≥max(1,Δ(H)). Assign a fresh selected prime r to every edge and demand sign + at one endpoint and − at the other. Give vertex v exactly D−deg(v) private selected primes and pin their signs arbitrarily. Let E_v be the event all signs required by v match, and X=Σ_v 1(E_v). Adjacent events are incompatible; a nonadjacent set has disjoint sign supports. Hence, conditionally on splitting L, with a=2^(−D) and independent-set polynomial I_H,
```
Pr(all v∈S pass) = 0 if S contains an edge, else a^|S|;
E[(1+t)^X] = I_H(a t).
```
These are exact relative natural densities of rational primes, not probabilities assigned to a formal Frobenius matrix without an arithmetic realization.

In this coordinate model one can compress pure incompatibility by a biclique cover: a sign coordinate produces the complete bipartite graph between the vertices demanding opposite signs. But if every compatible pair must also have density equal to the product of its marginals, then no compatible pair can share a coordinate with the same demand: fixing that bit jointly has probability 1/2 instead of 1/4. Thus each shared coordinate can appear at at most two vertices, with opposite signs, and **at least one shared coordinate per edge is necessary**. Product preservation has a stricter budget than incompatibility alone.

For D=3, the four-vertex star and a triangle plus an isolate have identical first two factorial moments, and void probabilities 279/512 and 280/512 respectively. This discrepancy also holds at arbitrary finite moment depth: for k≥1 use clique-size lists obtained by splitting the integers 0,…,2^(k+1)−1 by binary digit parity and adding one to each number. The generating difference of the powers before adding one is ∏_(j=0)^k(1−z^(2^j)), which has a zero of order exactly k+1 at 1. Thus the two lists have equal power sums through k and unequal at k+1; Newton identities give the same elementary symmetric coefficients through k and different at k+1. The graph polynomial for a disjoint union of cliques of sizes b_i is ∏(1+b_i z). Use the same D for both banks and obtain **exact** (not asymptotic-normalized) matching and discrepancy in true prime-density moments.

## Base-6 Artin gates: neutral away from the marked primes, explicit at them

Write F_q=Q(ζ_q,6^(1/q)) for a prime q. The Artin index gate at q passes when Frobenius is not the identity in F_q; for unramified p this is exactly that q does not divide the index of 6 in F_p*. For q≥7, the Galois group is the affine group of size m_q=q(q−1): 6 has valuation 1 at each prime over 2 in Q(ζ_q), and the cyclotomic extension is unramified at 2, so the radical has degree q. Inertia over q projects surjectively to the fully ramified cyclotomic group. Its normal closure in the affine group is the full group: commute an inertia element of nontrivial multiplier with any nonzero translation and obtain a nonzero translation. Thus any Galois quotient unramified over q is trivial. The field F_q is disjoint from the composite of L and all the other F_j under consideration, since that composite is unramified at q; F_j can ramify only at 2,3,j. Induction gives simultaneous product independence for every finite set of these q≥7 gates. Each selected r≡1 mod 4 has Q(√r) as its unique quadratic cyclotomic subfield.

For a selected prime r whose gate is required to pass, the signed probabilities become exactly
```
Pr(− | pass at r) = m_r/[2(m_r−1)],
Pr(+ | pass at r) = (m_r−2)/[2(m_r−1)].
```
The only removed element is the identity, which has + sign. A selected prime omitted from the sieve remains a fair bit. Thus after conditioning on any finite collection of Artin gates and on splitting L (when the condition has positive density), bits are still independent with those explicit biases. The graph formula becomes the **weighted** independence polynomial, with activity w_v t where w_v is the product of each requested sign probability at vertex v. Unmarked Artin gates at other primes do not disturb this conditional law. The equal-weight high-moment matching refers to the uncharged or unconditioned case; it should not be transferred automatically to the biased weights.

For completeness the low gates are nonempty and have relative probability 4/15 together on the split stratum. The automorphism [i] over Q(i) has determinant 1 on odd-prime torsion; it is nonscalar over F_3 by irreducibility of X²+1 and over F_5 because either scalar root has determinant 4. The centralizers have sizes 8 and 16 respectively, so [L:Q] is a power of two. L contains ζ_3 and ζ_5 by the Weil pairing; hence F_3 L and F_5 L have degrees 3 and 5 over L, since neither odd prime can divide [L:Q]. For q=2 the relative degree is also 2: p=1861 splits L (exact check of 9 rational 3-torsion and 25 rational 5-torsion points) but 6 has sign −1 there. This verifies F_2⊄L. These relative degrees are pairwise coprime and the extensions are Galois, so the pass probabilities are 1/2, 2/3, 4/5 independently. The same sample p even passes the only other index-prime gate at p−1, namely 31. Thus for a fixed finite cutoff Y≥5 the relative density of the whole finite sieve on the split stratum is
```
(4/15) product_(7≤q≤Y, q prime) (1−1/[q(q−1)]).
```
Its finite-sieve limit is positive, but interchanging this limit with the prime-count limit is precisely where the infinite Artin problem remains. This construction makes a genuine two-prime marked sieve law exact, not the missing middle index range.

## Three archived transfers

- [March S60 orbit and Walsh sign law](https://github.com/eliottcassidy2000/math/commit/0485efbe4321eebc7c6079d3cf75577189fa9b57): test joint marks rather than infer all moments from degree two. Here the first missing factorial moment can be placed at any order, with projective data fixed throughout.
- [June S703 Galois derived-series lens](https://github.com/eliottcassidy2000/math/commit/6560de37873a2497abe973d571f9e21c95556f4b): identify which quotient loses a sign and which normal closure destroys an intersection. Here the affine multiplier/translation commutator makes high Artin disjointness a ramification fact rather than a heuristic.
- [July S432 quadratic-character tournament dictionary](https://github.com/eliottcassidy2000/math/commit/d5d2b15a500910dd924a53a1d09aabc828951723): carry the quadratic character in the orientation itself; compare the marked Hamming defect with the bare transitive isomorphism class that forgets it.

## Exact replay

All 64 labeled four-vertex graphs, 46,656 full sign assignments with D=3 across the graphs, both fair and weighted factorial coefficients. The arithmetic check verifies p=1861 is prime, the two torsion kernels and the base-6 gates there, and twelve actual twist traces.

```js
function curve(p,d=1){
 const mod=x=>(x%p+p)%p, pow=(a,n)=>{let s=1;a=mod(a);for(;n;n=Math.floor(n/2),a=mod(a*a))if(n%2)s=mod(s*a);return s;};
 const roots=Array.from({length:p},()=>[]);for(let y=0;y<p;y++)roots[mod(y*y)].push(y);
 const pts=[null];for(let x=0;x<p;x++)for(const y of roots[mod(x*x*x-d*d*x)])pts.push([x,y]);
 function add(A,B){if(!A)return B;if(!B)return A;const [x,y]=A,[u,v]=B;if(x===u&&!mod(y+v))return null;
  const m=x===u?mod((3*x*x-d*d)*pow(2*y,p-2)):mod((v-y)*pow(u-x,p-2));const t=mod(m*m-x-u);return[t,mod(m*(x-t)-y)];}
 function mult(A,k){let B=null;while(k){if(k%2)B=add(B,A);A=add(A,A);k=Math.floor(k/2);}return B;}
 return {a:p+1-pts.length,n:pts.length,k3:pts.filter(p=>!mult(p,3)).length,k5:pts.filter(p=>!mult(p,5)).length,pow};
}
const ok=(b,s)=>{if(!b)throw Error(s);};
const p=1861;for(let i=2;i*i<=p;i++)ok(p%i!==0,"sample prime");
const E=curve(p);ok(E.n===1800&&E.k3===9&&E.k5===25&&E.a===62,"two-prime identity");
ok([2,3,5,31].map(q=>E.pow(6,(p-1)/q)).join(",")==="1860,1406,1376,1676","sample gates");
const primes=[13,17,29,37,41,53,61,73,89,97,101,109];
for(const r of primes){for(let i=2;i*i<=r;i++)ok(r%i!==0,"bank prime");ok(r%4===1&&curve(p,r).a===E.a*(E.pow(r,(p-1)/2)===1?1:-1),"actual trace twist");}
const pop=x=>x===0?0:1+pop(x&(x-1));
function choose(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
let assignments=0;
for(let g=0;g<64;g++){
 const req=Array.from({length:4},()=>[]);let d=0;
 for(let k=0;k<6;k++)if(g>>k&1){const [i,j]=pairs[k];req[i].push([d,0]);req[j].push([d++,1]);}
 for(const R of req)while(R.length<3)R.push([d++,0]);
 const m=primes.slice(0,d).map(r=>BigInt(r*(r-1))), coeffs=[0n,0n,0n,0n,0n], fair=coeffs.slice(), biased=coeffs.slice();
 for(let mask=0;mask<(1<<d);mask++){
  const X=req.filter(R=>R.every(([j,b])=>(mask>>j&1)===b)).length;
  let weight=1n;for(let j=0;j<d;j++)weight*=m[j]/2n-((mask>>j&1)?0n:1n);
  fair[X]++;biased[X]+=weight;assignments++;
 }
 let iCounts=[0,0,0,0,0];
 for(let S=0;S<16;S++){
  let bad=false;for(let j=0;j<6;j++)if(g>>j&1){const [a,b]=pairs[j];if((S>>a&1)&&(S>>b&1))bad=true;}
  if(bad)continue;
  iCounts[pop(S)]++; const signs=new Map();
  req.forEach((R,v)=>{if(S>>v&1)for(const [j,b] of R){ok(!signs.has(j),"independent disjoint");signs.set(j,b);}});
  let weight=1n;for(let j=0;j<d;j++)weight*=signs.has(j)?m[j]/2n-(signs.get(j)?0n:1n):m[j]-1n;coeffs[pop(S)]+=weight;
 }
 for(let k=0;k<=4;k++){
  let f=0n,b=0n;for(let x=k;x<=4;x++){f+=fair[x]*choose(x,k);b+=biased[x]*choose(x,k);}
  ok(f===BigInt(iCounts[k])*(1n<<BigInt(Math.max(d-3*k,0)))&&b===coeffs[k],"factorial coefficients");
 }
}
return {prime:p,curves:13,graphs:64,assignments};
```

## Extension: any simplicial nerve via parity twists, without an OR of prime classes

[Kaczynski's grouped CRT construction](https://github.com/eliottcassidy2000/math/commit/a54cf4152ed639a0786792edbf82850fd76e0d15/05-knowledge/results/kaczynski_erdos25_affine_packet_nerve_and_erdos40_simultaneous_sidon_20261211.md) realizes higher-order obstructions. There is a signed Frobenius variant with **one conjunction per vertex**, not a union of alternative prime classes.

For a minimal missing face S={v₁,…,v_m}, m≥2, use m−1 fresh base primes and their independent bits x₁,…,x_(m−1) (0 means positive sign). At v_j for j<m impose x_j=0, and at v_m impose Σx_j=1 over F₂. The last relation is itself one actual quadratic twist, by the product of this block's primes, because its quadratic character is the parity character. All m demands together are impossible. Every proper subcollection has full row rank: if the parity row is present, at least one of its coordinates is not pinned, and otherwise the system is standard basis rows.

Use disjoint blocks for distinct minimal missing faces, and pad each vertex with private positive-sign tests until all have D demands. Any face then imposes D·|S| independent affine equations, giving exact density 2^(−D·|S|) on the split stratum; a nonface has density 0. Thus E[(1+t)^X]=Σ_(faces S)(2^(−D)t)^|S| for arbitrary finite simplicial complexes containing their singletons. In particular the boundary of one (m−1)-simplex has exactly independent intersections through order m−1 and fails at order m. The m−1 underlying independent bits are minimal for a one-linear-condition-per-vertex block if its proper intersections are required to have the full product weights (any m−1 of its rows have rank m−1).

The Artin-side correction also has an exact form. Bit x_i has independent probability π_i of 0, as in the prime-by-prime formula above. If a block includes standard pins x_i=0 for i in I, multiply Π_(i∈I) π_i. If it also includes the parity vertex, multiply further by (1−Π_(i∉I)(2π_i−1))/2, including the empty-product convention. Distinct blocks and private padding still multiply. This formula retains genuine higher-order incompatibility after the Artin sieve, but compatible marginal products no longer follow automatically from linear independence with biased bits. Physically an underlying one-arc change updates any derived parity that uses that arc; those derived outputs are not separate independent metagraph coordinates.

### Exact parity replay (JavaScript function body)

```js
let faces=0;
for(let d=1;d<=10;d++){
 const full=(1<<d)-1;
 for(let S=0;S<(1<<(d+1));S++){
  const pins=S&full, parity=Boolean(S>>d), degree=pins.toString(2).replace(/0/g,"").length;
  let count=0;
  for(let x=0;x<=full;x++)if(!(x&pins)&&(!parity||x.toString(2).replace(/0/g,"").length%2))count++;
  const expected=parity&&pins===full?0:2**(d-degree-Number(parity));
  if(count!==expected)throw Error("missing-face block");
  faces++;
 }
}
return {faces};
```
