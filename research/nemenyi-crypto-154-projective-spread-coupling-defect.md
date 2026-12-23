# Note 154 transfer: exact line-spread obstruction in simultaneous categorical coupling

2026-12-23. [Source 000154](https://github.com/anthropics/crypto-notes/tree/main/notes/000154-matching-no-small-sdp): README and detailed idea and main proof read (odd-cut slack factorization, Tseitin pseudoexpectation, matching gadgets, decoy Parseval bound, square-root norm compression, alternating average/root recurrence). Lifting, other polytopes and limits sampled; Lean not rerun. This note transfers the **integrality obstruction** to a projective hyperedge model, not the PSD extension lower bound.

## Exact simultaneous coupling on projective points

Let q be a prime power, d>=2, and v=(q^(d+1)-1)/(q-1). At each point of PG(d,q), the random label is a uniformly chosen incident projective line. Each pair of points shares exactly one possible label, and the number of lines through a point is R=(q^d-1)/(q-1)=(v-1)/q. Thus each pair has TV distance 1-1/R.

Claim: the minimal total expected pair-disagreement across joint couplings is

    binom(v,2) - v*q/2 + (q^2/2)*1[d even].

The same value is attainable with every pair having identical disagreement probability. Equivalently the sharp uniform factor over the pairwise TV lower bound is 1 for odd d, and

    1 + q^2 / (v*(v-1)*(1-1/R))

for even d. At plane dimension d=2 this specializes to 1+1/v; e.g. the Fano plane factor is 8/7. At PG(4,2) it is 1+4/(31*30*(1-1/15))=1+1/217. At PG(4,3) it is 1+9/(121*120*(1-1/40))=1+1/1573.

### Proof of the upper agreement bound

A deterministic assignment of incident line labels partitions the points into groups of size at most q+1, each lying in its named line. Full groups of size q+1 are disjoint complete lines; let h be the number of points left outside these full lines. The number of equal-label pairs is at most v*q/2-h/2: each point in a full group contributes q/2, and each other point at most (q-1)/2.

If d is even, h≡1 mod(q+1). Furthermore the holes in any hyperplane H have cardinality congruent to h mod q. Every full line has either 0 or q points outside H, while the total number of points outside H is q^d. Suppose h<q². Then h=1+j(q+1), 0<=j<=q-2, so every hyperplane contains at least j+1 holes. But the mean hyperplane intersection size is h*(q^d-1)/(q^(d+1)-1)<h/q=j+(j+1)/q<j+1, contradiction. Thus h>=q². This is a q-divisible strengthening of the bare residue obstruction h≡1 mod(q+1). If d is odd, the trivial h>=0 is enough.

### Construction attaining the bound

Write the vector dimension as m=d+1. If m is even, identify F_q^m with F_(q²)^(m/2). The one-dimensional subspaces over F_(q²) partition the nonzero vectors and are two-dimensional over F_q; hence their projectivizations partition all points into lines.

If m is odd, repeatedly split F_q^m=A⊕B with dim A=2 and dim B=m-2>=3, identifying A with a two-dimensional F_q subspace of the field F_(q^(m-2)). For each t in that field, the graph x↦t*x is a two-dimensional subspace of A⊕B. For any x≠0 and y∈B there is exactly one t with y=t*x; hence these graphs partition all vectors with nonzero A-coordinate into disjoint projective lines. Iterate on the remaining B until dim B=3. In the remaining projective plane, keep one full line L, choose a point P of L, and partition the q² points outside L into the q other lines through P with P removed. These last q groups each have q members. Thus h=q² and the bound is attained.

Each group receives the full line that contains it. Randomly apply an element of PGL(d+1,q) to the resulting deterministic assignment. This group is transitive on incident point-line flags and on pairs of distinct points. The first property gives exactly the stipulated marginal at every point; the second makes all pair agreement probabilities equal. This matches the bound for their sum, so also minimizes the maximum pair disagreement/TV ratio.

The marginal overlap is 1/R, not 1/(q+1) in higher dimension: these coincide only in a projective plane. The pairwise benchmark agreement sum is binom(v,2)/R=v*q/2.

### Independent plane variant

In any finite projective plane of order q (not necessarily Desarguesian), the same construction works by choosing the full line uniformly and then an independent uniform point of that line. For a named point and one of its incident lines the probability of receiving that line is 1/v+(q²/v)/(q+1)=1/(q+1). For two points, agreement occurs when their shared line is the full line or when the full line avoids both and the chosen point is its intersection with their shared line. The agreement probability is (q²+1)/((q+1)v). The upper bound follows from any two lines intersecting. No transitivity required in this variant.

## Exact replays

Constructed partitions by the field-graph algorithm for q=2,3 and vector dimensions m=3,4,5; checked point disjointness/exhaustion, each group lying in its labelled line, and equal-pair count. Results (q,m,v,equal pairs): (2,3,7,5), (2,4,15,15), (2,5,31,29), (3,3,13,15), (3,4,40,60), (3,5,121,177). Independently enumerated all 3^7=2187 assignments of incident lines on the Fano plane: frequencies by equal-pair count 0..5 are 24,420,924,462,336,21. Maximum 5 (not 7).

Replay Fano:
```js
let lines=[];for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++){let l=[a,b,a^b].sort((a,b)=>a-b);if(!lines.some(x=>x.join()===l.join()))lines.push(l)}
let legal=Array.from({length:7},(_,i)=>lines.map((l,j)=>l.includes(i+1)?j:-1).filter(x=>x>=0));let hist={};function rec(x){if(x.length===7){let c=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)c+=x[i]===x[j];hist[c]=(hist[c]||0)+1;return}for(let z of legal[x.length])rec([...x,z])}rec([]);console.log(hist)
```

## Crosswalk

* [Session 87 partial-spread port compression](https://github.com/eliottcassidy2000/math/commit/561e458813b2dec430037f8ae56371de1d6cae58): disjoint projective block packing now pays the exact global incompatibility bill.
* [Prime-switching support covers as projective pencils](https://github.com/eliottcassidy2000/math/commit/da27c503e043b15a068b1007956accb0912dc48b): the final plane repair is precisely a full line plus q punctured pencil lines.
* [March S40 hereditary BIBD topology](https://github.com/eliottcassidy2000/math/commit/76305668cff466e350d4a760d2cb4bf530cdc3e8): a common Fano incidence model exhibits a dimension-dependent separation; pairwise incidence is insufficient to predict simultaneous global agreement.
* Cauchy's [odd-cycle matching seam repair](https://github.com/eliottcassidy2000/math/commit/afd741b0ecba07fda61a645c5f7d6642df9d00a9) concerns graph pair matchings, while this model has one named color supported on an entire line. The q-divisible hole condition is the analogue of retaining the genuine seam rather than only a quotient count. It extends the earlier [pair-private blossom coupling](https://github.com/eliottcassidy2000/math/commit/cc5093af0e6634f791713c8ed636b9a2cedc0a82), which handles support sizes at most two. No PSD size statement for the hypergraph model follows from this argument.
