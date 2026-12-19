# The first temporal three-zero stencil of a tribonacci clock

The [cubic coset law](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) counts zeros of one read, and the [pairwise-overlap law](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md) takes simultaneous reads on different clocks. Here keep one clock and move the read through consecutive times.

Let q=p^k, p odd, and take a primitive tribonacci seed (a,b,c) over Z/q, up to multiplication by units. Then:

* No four consecutive positions contain three zeros modulo q.
* The only five-slot zero set with at least three zeros is {0,3,4}, with unique projective seed [0:1:−1]. This is a seed class, not a guarantee that a particular orbit visits it.
* Put L=q+q/p and N=q²+q²/p+q²/p². The counts of projective five-slot windows with exactly 0,1,2,3 zero positions are **N−5L+9, 5L−17, 7, 1**. In four slots they are **N−4L+6, 4L−12, 6, 0**. The total over projective seeds of five-slot windows with at least two zeros is eight at every odd prime-power precision.

## Proof

The five read rows are e₁,e₂,e₃,(1,1,1),(1,2,2). Every pair has a unit 2×2 minor. The ten 3×3 determinants in lexicographic order of triples are 1,1,2,−1,−2,0,1,1,−1,1. Thus all triples with zero values must be the exceptional {0,3,4}; indeed row 4 is twice row 3 minus row 0 (zero-based). Solving the exceptional triple yields (0,b,−b), primitive iff b is a unit. The transition (a,b,c)→(b,c,a+b+c) is invertible, so the same argument applies at each new starting time.

A unit-normalized primitive vector in a rank-two free module has L classes, and in rank three N; normalize the first unit coordinate to 1. Each single read therefore marks L classes and each pair marks one. Of the ten pairs, three mark the same class, leaving seven classes with exactly two zeros. Counting incidences gives 5L−2·7−3=5L−17 singletons and hence the zero-free count. Four slots use six disjoint pair intersections.

In the index-three projective orbit case at p, the exceptional class belongs to one coset only; that coset has one occurrence per projective period and the other two have none. In particular the [maximal short order](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md) gives one actual occurrence, not three. More precisely, the unique pair-start classes for lags 1, 3, and 4 are all in that same coset: they are the exceptional seed shifted by 3, 0, and 0 respectively. Thus those three pair placements cannot select different clocks. Over Z/p^k the theorem counts seed classes only; an orbit could miss them.

## Seven phases suffice for three distinct cosets

This improves [the distance-only bound of eight](https://github.com/eliottcassidy2000/math/blob/2cbc73694164ba595ceab7830624ec95d51ab569/research/chan-pak-tribonacci-simultaneous-nonzero-windows.md) when the cubic is irreducible over an odd F_p, the projective period is at least seven, and the three seeds are in distinct cosets. As in the distance-only bound, a bad window yields a word of length seven in three colors, one vanishing clock chosen at each time, and each positive same-color distance can appear only once globally (intersect a line with its nonidentical translate). Label the coset of the unique five-slot stencil color 0, or choose any one color 0 if that coset is absent. Distances 1,3,4 must be owned by color 0 if used. If all three are used, the witnesses must be the edges of one translate of {0,3,4}: running the color-0 clock backwards from a pair of gap 1 to the unique start of gap 3 costs exactly three steps by the stencil. The constraint on relative addresses is modulo the projective period s. For the enumeration at s>=7, use that modular constraint, not literal equality.

```js
// For s>8 modular equality in this test agrees with literal equality;
// the displacement in the only nontrivial comparison is <= 8.
for(const s of [7,8,9]){
  let survivors=0;
  for(let mask=0;mask<3**7;mask++){
    const c=Array.from({length:7},(_,i)=>Math.floor(mask/3**i)%3);
    const D=[]; let ok=true;
    for(let i=0;i<7;i++) for(let j=i+1;j<7;j++) if(c[i]===c[j]){
      const k=j-i;
      if(D[k] || ([1,3,4].includes(k) && c[i]!==0)) ok=false;
      D[k]=[i,j];
    }
    if(!ok) continue;
    const [A,B,C]=[D[1],D[3],D[4]];
    if(A && B && C && ((A[0]-B[1])%s || (B[0]-C[0])%s)) continue;
    survivors++;
  }
  if(survivors!==0) throw Error([s,survivors]);
}
```

The result is simultaneous nonvanishing modulo one prime. It is not a simultaneous prime-attainment claim.

## When this transfers to absolute differences

For a fixed pattern of signs in an absolute-difference cone, a depth-d output is a linear filter P(E) of the original tape, E denoting shift. A window of five such outputs obeys the same cubic recurrence modulo q if its cones use a common translated stencil P and the input satisfies the cubic recurrence throughout the required window of d+5 entries. If X³−X²−X−1 is irreducible mod p and P is nonzero modulo that cubic, the filter preserves primitivity of a primitive input state: modulo p, P(E) is multiplication by a nonzero element in the cubic field. A concrete case is when each parent row uses a common choice of sign across the needed cells, so P=±(X−1)^d; the cubic evaluates to −2 at 1 and cannot divide it for odd p. The exact exceptional stencil then applies to the five filtered values.

This is a local diagnostic: a violation rejects the combined recurrence, common-stencil and primitive-state hypotheses. Prime half-gaps have not been shown to obey these hypotheses, and no prime-run bound or Hamilton-path coverage follows.

Three archive comparisons from the [founding atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): the marked tetrahedral collar T04 distinguishes a read configuration from its carrier, here four independent-in-triples views rather than four state coordinates; the pair-of-pants closure A03 likewise needs the named triple relation, supplied here by row 4 = 2 row 3 − row 0 and not by pair counts; the local-extension sidecar A07 motivates checking the integral minors, which here remain units at every odd power, but fail to certify the same windows at 2. In characteristic two [0:0:1] already has three zeros in the first five slots, at positions {0,1,4}.

## Replay

```js
let checked=0;
for(const [p,k] of [[3,1],[5,1],[7,1],[11,1],[13,1],[17,1],[19,1],[31,1],
  [43,1],[61,1],[101,1],[3,2],[3,3],[5,2],[7,2],[11,2]]){
  const q=p**k,L=q+q/p,N=q*q+q*q/p+q*q/p/p, h=Array(6).fill(0);
  const put=(a,b,c)=>{
    const values=[a,b,c,(a+b+c)%q,(a+2*b+2*c)%q];
    const J=values.map((z,i)=>z===0?i:-1).filter(i=>i>=0);
    if(J.length>=3 && String(J)!=="0,3,4") throw Error(J);
    h[J.length]++; checked++;
  };
  for(let a=0;a<q;a++) for(let b=0;b<q;b++) put(1,a,b);
  for(let a=0;a<q;a+=p) for(let b=0;b<q;b++) put(a,1,b);
  for(let a=0;a<q;a+=p) for(let b=0;b<q;b+=p) put(a,b,1);
  if(String(h)!==String([N-5*L+9,5*L-17,7,1,0,0])) throw Error([p,k,h]);
}
if(checked!==38908) throw Error(checked);
```
