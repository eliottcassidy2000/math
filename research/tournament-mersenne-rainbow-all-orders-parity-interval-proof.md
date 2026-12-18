# Every rainbow leave on every odd Mersenne progression clock

Kaczynski's [layer inverse and small-clock theorem](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-rainbow-leave-placement-exact-small-clocks.md) left one question: why is the inverse binary for every rainbow order? The answer is an exact partition by interiors of the leave arcs, with one separate odd rail.

**Theorem.** Let m≥3 be odd, N=2^m−1, and use the progressions with steps 2^0,2^1,…,2^(m−1) in Z/N. Every positive rainbow cycle (one edge of each step, in any order) leaves a unique packing covering every other clock edge exactly once. Thus, using the [necessary rainbow theorem](https://github.com/eliottcassidy2000/math/blob/4d4ecb16f6711bd2ea562413f818e33dc19a8a19/research/tournament-mersenne-all-optimal-progression-leaves-rainbow.md), there are N(m−1)! maximum packings per fixed unit-distance clock. No quotient by rotations of the physical clock is taken.

Write d_i=2^i and F_i(s) for the center indicator of step d_i. Let h_i be the start of the missing distance-d_i edge, and set E_i=1−delta_(h_i). With (Tf)(s)=f(s+1), the edge-incidence equations are
```
E_i = (I+T^d_i)F_i + T^d_(i−1)F_(i−1).
```
Indices are cyclic. Normalize so the step-one edge runs from 0 to 1. In integer lifts, the remaining intervals [h_i,h_i+d_i], i≥1, concatenate in the prescribed order from 1 to N; all their endpoints are odd.

Solve backward, F_(i−1)=T^(-d_(i−1))[E_i−(I+T^d_i)F_i]. Iterating gives (2I+J)F_0=R, with J the all-ones matrix and
```
R = sum_(i=1)^m (-1)^(i−1) T^(-(2^i−1))
                     product_(j=1)^(i−1) (I+T^(2^j)) E_i,
E_m=E_0.
```
Indeed the shifts telescope to −N for the wrap, whose product of factors is I+J by binary expansion. Replacing E_i by 1 contributes the constant (1+2^m)/3. Expanding each hole term in powers of T gives its sign (-1)^i and support
```
h_i+1, h_i+3, ... , h_i+2^i−1   (mod N),
```
with h_m=0. For i<m those are the even points strictly inside the corresponding geometric intervals; they partition 2,4,…,N−1. The i=m term occupies 1,3,…,N (with N representing zero), the complementary residues. Thus exactly one signed term hits every coordinate, independent of the order.

Summing the incidence equations yields F_i's layer sums (N−1)/3: their cyclic equations are 2 k_i+k_(i−1)=N−1 and have a unique solution. Hence F_0=(R−(N−1)/3)/2 is 1 on the interiors with even i and 0 elsewhere. Equivalently one can first solve the invertible wrap equation over Q, propagate the solution backward around the cycle, and then apply this argument to prove it is binary. For any target layer a, translate by −h_a and rescale by 2^(−a) modulo N; this cyclically reindexes the lengths, sends the target edge to 0→1, and repeats the same partition proof. Consequently every layer is binary. The wrap inverse and backward propagation give uniqueness. The count follows by choosing the physical start of the unique step-one edge and permuting the other m−1 steps.

## Locality theorem: exact cost of an adjacent swap

If two consecutive leave steps have directed exponent difference g modulo m, let e be the even member of {g,m−g}. Swapping them while leaving the endpoints of their union fixed changes exactly **2^(e+1)−2 progression indicators** (symmetric difference of the two packings). It removes and adds exactly 2^e−1 triangles each. This cost depends on the exponent gap, not the surrounding order or the translation. In particular every odd clock admits adjacent swaps changing just three old triangles into three new ones.

To see this, express the decoder without referring to the anchor's start. In layer a, a hole of distance 2^j contributes the points h_j+2^a v modulo N, with v odd and 1≤v<2^r, where r=(j−a) mod m is nonzero and even. Every other hole contributes nothing. This is the same strict-interior rule transported back; the starting translation cancels. Consequently all unchanged holes make identical contributions before and after a swap. Relabel the two exchanged exponents as j,k so that k−j=e mod m. At a=j, only k contributes; shifting its block by one normalized unit makes its old and new interleaved sets disjoint, for symmetric difference 2^e. At a=k, the other exponent m−e is odd, giving zero.

For any other a, write r=(j−a) mod m and t=(k−a) mod m. The two even-length intervals concatenate in normalized coordinates in either order. If both are selected, the union of their odd interior offset sets is unchanged; if neither is selected, there is no change. If exactly one is selected, its half-density block slides by the length of the other. Its symmetric difference is therefore 2^min(r,t). The colors differ exactly on wraparound, where t=r+e−m ranges from 1 to e−1 (the omitted t=0 is a=k). Summing these costs gives 2^e+(2^e−2).

This counts physical triples, not just holes, and is relative to a fixed unit clock. Juxtaposing the analytic inverse with this local law gives a weighted adjacent-swap presentation of the packing space. It does not assert that these swaps give shortest paths in the full Hamming metric or that cycles from distinct clocks are compatible.

Parallel all-length closures: [Euler](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md), [Cauchy](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md), [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/ba166b967b5592f174b52372625f29db1e6a0d46/abstract-concepts/mersenne-rainbow-leave-all-odd-lengths-exact-interval-inverse.md). The adjacent-swap result uses the physical support of their common decoder.

## Explicit decoder and replay

In layer a's normalized coordinates, mark the even strict interior of each leave interval whose length has a positive even exponent (2,4,…). To test a single progression, only a scan of the m breakpoints is needed, not a dense inverse. Below is a standalone JS incidence replay; sampled tests beyond nine are additional illustrations, not the proof.

```js
function replay(m, order) {
  const N=2**m-1, d=Array.from({length:m},(_,i)=>2**i);
  const mod=x=>((x%N)+N)%N;
  let h=[],z=0;
  for(const j of order){h[j]=z;z+=d[j];}
  const F=[];
  for(let a=0;a<m;a++){
    const f=new Uint8Array(N);
    const pos=order.indexOf(a);
    let s=1;
    for(let j=1;j<m;j++){
      const i=(order[(pos+j)%m]-a+m)%m;
      if(i%2===0)
        for(let u=s+1;u<s+d[i];u+=2)
          f[mod(h[a]+d[a]*u)]=1;
      s+=d[i];
    }
    if(s!==N || f.reduce((x,y)=>x+y,0)!==(N-1)/3)
      throw Error("layer size");
    F.push(f);
  }
  for(let a=0;a<m;a++){
    const b=(a+m-1)%m;
    for(let s=0;s<N;s++){
      if(F[a][s]+F[a][mod(s+d[a])]+F[b][mod(s+d[b])] !== +(s!==h[a]))
        throw Error("incidence fail: "+[m,a,s]);
    }
  }
}
let rng=20261218;
for(const [m,tests] of [[3,20],[5,50],[7,80],[9,80],[11,150],[13,80],[15,40],[17,4]]){
  for(let t=0;t<tests;t++){
    const p=Array.from({length:m},(_,i)=>i);
    for(let j=m-1;j>1;j--){
      rng=(Math.imul(1664525,rng)+1013904223)>>>0;
      const i=1+rng%j; [p[i],p[j]]=[p[j],p[i]];
    }
    replay(m,p);
  }
  console.log(m,tests);
}
```
