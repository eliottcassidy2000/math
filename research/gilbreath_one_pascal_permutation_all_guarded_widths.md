# One block permutation for every guarded Pascal width

[The affine-stabilizer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/5efb6dd0f7446656465d03da8f14e17741216d91/abstract-concepts/pascal-inverse-submask-affine-stabilizer.md) uses slope three except at one quarter-spacing width, where it changes the wiring. A single (not necessarily affine) permutation of each block works for **all** widths in the upper half of that block's range.

Let P=2^H≥8 and let S(b) be the submasks of b in Z/P for 1≤b<P/2. There exists a permutation π of Z/P such that, simultaneously for every such b and every x,y,
```
π(x+S(b)) ≠ y+S(b).
```
For P=4 the statement fails: the four translates of S(1) are the edges of a 4-cycle, and a permutation cannot send all four into its two nonedges. Thus 8 is the least width scale with this separation property.

## Large blocks: separate the events by occupied addresses

Take a uniform random permutation. For each b and translated domain and range of size w=|S(b)| (a power of two), forbid every canonical event that prescribes a bijection between those two sets. Its probability is 1/(P)_w where (P)_w is the falling factorial. Assign it local-lemma weight x_E=2^w/(P)_w. Canonical events have a lopsided dependence graph given by incompatible partial assignments by [Lu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v14i1r63); making events adjacent whenever they share a domain or range coordinate yields a permissible supergraph.

For one fixed domain coordinate there are at most w shifts containing it and at most P target shifts. Summing over the w! bijections gives weight at most wP 2^w/binom(P,w) for that b. The same applies to a fixed range coordinate.
- At w=2 there are H−1 possible b, namely powers of two through P/4. Their total weight at a coordinate is at most 16(H−1)/(P−1).
- For w≥4, the sequence F(w)=w 2^w/binom(P,w) has increasing successive ratio 2(w+1)^2/[w(P−w)], hence its maximum for 4≤w≤P/2 is at an endpoint. For powers P≥1024 the upper endpoint is at most (P/2)(P+1)2^(−P/2), less than F(4)=64/binom(P,4) (use binom(P,P/2)≥2^P/(P+1)). There are fewer than P/2 widths, hence the contribution at one coordinate is at most 32P²/binom(P,4).

Let L be the sum of the two displayed bounds. For powers P≥1024 it is less than log(2)/4: both bounds are decreasing on these powers and the check at 1024 gives L<0.142. An event on w addresses has neighboring weights summing to at most 2wL. All x_E≤1/2. Thus the product of (1−x) over neighbors is at least exp(−4wL)>2^(−w), and multiplying by x_E dominates the event probability. The lopsided local lemma gives a permutation avoiding every event. This is existence, not a closed bit formula for large P.

## Small blocks and the guarded read

The finite certificates below give P=8,16 explicitly. For P=32,64,128,256,512, swap the lowest bit with the P/4 bit and then multiply by 3 mod P. The exact replay checks every b, every source shift, and every possible target shift by matching the image of one designated element. The bit formula beyond the tested range is not used in the proof.

For the full polynomial read G=(1+z)^r, P/2<r<P, the [inverse classification](https://github.com/eliottcassidy2000/math/commit/9460de1d6f172076e1055e9ec60b62f528127e13) says a nonzero weight-two contact has phase support a cyclic translate of S(P−r). This remains true when the finite inverse crosses a block boundary or repeats its phases for several blocks. Applying π in each block maps the aggregate phase support by π, so it cannot remain a translate of the same S(P−r). Both nonzero rails have positive even contact weight, and not both weight two, so the combined weight is at least six for every r under the same wiring. This gives detection through five and fixed recovery through two in the fully guarded linear model. It gives neither a density lower bound for arbitrary reads nor an occurrence statement about sparse contacts of actual consecutive primes.

```js
function firstBad(P,f){
 for(let b=1;b<P/2;b++){
  let S=[];for(let t=b;;t=(t-1)&b){S.push(t);if(!t)break;}
  for(let c=0;c<P;c++){
   const T=S.map(t=>f[(t+c)&(P-1)]),u=T[T.length-1];
   if(S.some(v=>T.every(x=>(((x-u+v)&(P-1))&b)===((x-u+v)&(P-1)))))return {b,c};
  }
 }
 return null;
}
const fixed={8:[6,0,2,7,5,3,1,4],16:[6,12,14,11,3,7,4,10,5,1,9,13,15,2,0,8]};
for(const P of [8,16,32,64,128,256,512]){
 const K=P/4, f=fixed[P]??Array.from({length:P},(_,i)=>(3*(i^(((i^(i/K))&1)*(K+1))))%P);
 if(new Set(f).size!==P||firstBad(P,f))throw Error('permutation or clash '+P);
}
const P=1024, choose4=P*(P-1)*(P-2)*(P-3)/24;
if(16*(Math.log2(P)-1)/(P-1)+32*P*P/choose4>=Math.log(2)/4)throw Error('LLL threshold');
console.log('Seven small blocks and the large-block numerical threshold checked.');
```
