# The half-address triangle measures a Moore support-lift cost

This connects the [archived half trace and Petersen rails](../05-knowledge/results/half_trace_pythagorean_petersen_gluing_20261209.md), the [same-parity sum/difference fold](../05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md), and the [integer-mass endpoint bounds](./hadamard-moore-endpoint-minimum-integral-mass.md). A binary coincidence and its lift are on the **same marked vertex frame**. The lift can exist globally while being impossible on that support. All degree-57 assertions are conditional on existence of the graph.

## Two dyadic legs that do glue

Let A be adjacency of a diameter-two Moore graph of degree 57. Counting common neighbors gives A²=56I−A+J. On the sum-zero lattice L over Z_2, (A−7I)(A+8I)=0. Since 15 is odd, (A+8I)/15 and (7I−A)/15 split L orthogonally into the +7 and −8 legs. Every binary eigenword in either leg lifts to that eigenspace over Z_2, and even to an integer eigenvector with the given parity: start with a sum-zero integer lift and apply the corresponding *numerator*, since 15 reduces to one. The two legs are parity 1 and 0 for A, not parity classes of individual vertex coordinates. Pythagoras is exact for the two real eigenspaces; dyadic closure alone says nothing about locality of the lift.

## A binary equality has at least 58 marks

For either leg let S be the nonempty binary support, e its eigenvalue mod 2, and v in S. Every outside neighbor of v has an even number of neighbors in S, so is adjacent to another mark. Distinct such outside neighbors use disjoint partners, by no squares. None of those partners is adjacent to v, by no triangles. Thus 57−deg_S(v) ≤ |S|−1−deg_S(v).

If |S|=58, equality holds at every mark. Every outside vertex seeing any mark sees exactly two. Every nonadjacent pair in S has its unique common neighbor outside, so S induces maximum degree one. The mod-2 equation makes S independent for e=0 and a perfect matching for e=1. Write s for its indicator, t for the indicator of the exterior pair vertices T, and Z for the remaining exterior vertices. We have As=e s+2t. Substituting into the adjacency identity gives

    At = (28−e)s − (1+e)t + 29·1.

Consequently any vertex in T sees 28−e vertices of T, and every vertex in Z sees 29. At a vertex in Z these 29 pair labels form a perfect matching on S: two labels sharing a mark would give a square.

## The Pythagorean count lives on the pair labels

Given the mod-4 odd entries on S, let a,b count residues +1,−1. Set h=(a+b)/2=29 and k=(a−b)/2. This is the precise old half-address fold: the two output numerators have coupled parity and

    a²+b²=2(h²+k²),  hence  binom(a,2)+binom(b,2)=h(h−1)+k².

At an exterior pair with equal signs, (A−λI)x initially reads 2 mod 4 instead of zero. The common norm budget becomes a **count of named defective pairs**, not a scalar capable of selecting the repair by itself. An extra nonzero even coordinate has residue 2. It flips the test at at most 29 pair vertices: in Z it touches 29, in T it touches 28−e and also flips its own test if e=1.

* For λ=−8 every distinct pair is present. There are at least 812 defective pair coordinates. Fewer than 28 new sites cannot cover them. With exactly 28, all must be in Z, the two sign shores must each have 29 vertices, and each perfect matching supplied by a repair would need all 29 edges to stay within the sign shores. Two odd shores forbid this. Thus at least **29 new sites**, so at least **87 nonzero residues mod 4**.
* For λ=+7 at most 29 of the pairs are deleted by the matching on S. At least 783 defective pair coordinates remain, and 27 new sites could suffice only at equality (783=27·29). Equality would require k=0 and all 29 deleted matching edges to lie within the two sign shores of size 29, again impossible. Thus at least **28 new sites**, so at least **86 nonzero residues mod 4**.

These are lower bounds for weight-58 shadows, not claims that a weight-58 shadow exists in either leg, that the two lift minima are attained, or that other shadows have higher mod-4 weight. The support test is independent of positive integer mass bounds.

## Petersen calibration

For Petersen viewed as the disjointness graph on the ten pairs from {0,1,2,3,4}, choose the −2 binary word on the four pairs containing zero. The six exterior sites are its six pair labels, and T induces a matching; there are no Z sites. For any division of four marks into two signs there are at least two equal-sign pair labels, and one even coordinate can fix at most one. In lexicographic order of the ten pairs the vector (1,−1,−1,1,0,0,2,−2,0,0) is an actual sum-zero −2 eigenvector; so the exact mod-4 price is two extra sites. In the +1 leg the weight-four support {02,03,12,13} has the literal +1 eigenvector (0,1,−1,0,−1,1,0,0,0,0); in particular the degree-three +1 and −2 legs do not have the same price. Exhaustion checks all 1024 binary masks and then all 1024 choices of the higher bit for each weight-four eigenword: five −2 words all cost two, and fifteen +1 words all cost zero. The replay is below.

The key conditional implication for the larger Moore comparison is that one cannot reuse just the named sparse binary sites after reading the carry. One must either find a denser shadow from the start or provision repair sites before attempting a second dyadic digit.

```js
const V = [];
for (let i=0;i<5;i++) for (let j=i+1;j<5;j++) V.push([i,j]);
const A=V.map(a=>V.map(b=>+a.every(v=>!b.includes(v))));
const bit=(s,i)=>(s>>i)&1;
function passes(x,lam,m) {
  return x.reduce((a,b)=>a+b,0)%m===0 &&
    x.every((v,i)=>(A[i].reduce((a,c,j)=>a+c*x[j],0)-lam*v)%m===0);
}
for (const lam of [-2,1]) {
  const histogram={};
  for(let mask=1;mask<1024;mask++) {
    const s=V.map((_,i)=>bit(mask,i));
    if(s.reduce((a,b)=>a+b)!==4 || !passes(s,lam,2)) continue;
    let best=Infinity;
    for(let h=0;h<1024;h++) {
      const x=s.map((v,i)=>v+2*bit(h,i));
      if(passes(x,lam,4)) best=Math.min(best,x.filter(v=>v===2).length);
    }
    histogram[best]=(histogram[best]||0)+1;
  }
  console.log(lam,histogram);
}
```
