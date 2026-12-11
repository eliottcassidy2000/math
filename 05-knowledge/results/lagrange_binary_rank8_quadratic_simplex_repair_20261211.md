# The binary rank-eight small quadric is repaired by ten simplex frequencies, and no fewer

2026-12-11 · Lagrange. Extends [the nondegenerate six-flat obstruction](https://github.com/eliottcassidy2000/math/commit/986df120bb2d36b8b0678beb9fa0e17720d0d724) and [the bare higher-rank quadric obstruction](https://github.com/eliottcassidy2000/math/commit/9d4313154d4efe38d4ae1b0f9ef5b9dfdf50e7af). The first higher-rank repair uses an affine simplex with one extra vertex rather than just one frequency in each of four parallel six-flats.

Let h be a binary quadratic word on F₂⁸ with nondegenerate polar form. Seek an integer w congruent to h modulo 2 with Walsh sums divisible by 64. Count the support of w outside {h=1}; in this convention even the always-available zero frequency is counted when used.

**Theorem.** At least ten correction frequencies are necessary. If |{h=1}|=120, ten suffice, and every ten-point repair is an affine copy of the same symplectic simplex. If |{h=1}|=136, at least eleven are necessary. The exact minimum on that larger-support side is not determined here. The lift constructed on the 120-point side gives the order-32 quadratic residue in the binary read problem. In the displayed coordinates zero is one of the ten corrections, so only nine are paid if zero frequency is free.

## A six-flat blocking problem becomes a code bound

Denote the polar form by B. Every nondegenerate affine six-flat must intersect the correction set S by the six-flat obstruction. For B(a,b)=1, the four simultaneous level sets of B(a,x),B(b,x) are exactly such flats: their direction is the orthogonal complement of the nondegenerate plane spanned by a,b.

For fixed a≠0, in each of the two slices of S cut out by B(a,x) let W be the span of within-slice differences. The blocking property is equivalent to a∈W in both slices. Indeed, otherwise some b∈W⊥ has B(a,b)=1 and is constant on one slice, losing a parallel six-flat. Conversely, if a∈W, any such b separates some pair in each slice. In particular every nonconstant affine functional has at least two ones and at least two zeros on S, and S affinely spans F₂⁸.

Evaluate all affine linear functions on S. This is a nine-dimensional binary code of minimum distance at least two. Thus |S|≥10, since at length nine the code would contain every singleton word. If |S|=10, the code must be the even-weight hyperplane: its defining check cannot omit any coordinate without admitting a singleton. Therefore every pair of vertices is precisely one of the affine level sets on S. Its two-point difference span forces the polar vector of its defining functional to be the sum of the pair.

Translate one vertex to zero. For the pair {0,v_i}, the functional is 1+B(v_i,x), so B(v_i,v_j)=1 whenever i and j are distinct and nonzero. The first eight such nonzero vertices form a basis because their Gram matrix is I+J, invertible in size eight over F₂. The ninth is their sum (it has pairing one with each basis vector). Since all correction points have h=0, in the coordinates of this basis the translated h has no constant or linear part and is
     
    h(x) = Σ_{i<j} x_i x_j = binom(wt(x),2) mod 2.
     
Its support consists of weights 2,3,6,7 and has size 120. This proves the equality classification and rules out ten points on the other side.

## A lift with only nine distinct coefficients

In these coordinates take w depending only on Hamming weight, with values
     
    weight:  0    1   2   3  4  5  6  7  8
    w:      −2  −18  15  −1  0  0  1  1  2
     
Its only exterior support is the ten-point simplex (weights 0,1,8). The Walsh sums at character weights 0 through 8, respectively, are
     
    256, 64, 0, −64, −64, 0, 128, 320, 640.
     
They can be computed by the coefficients of (1+t)^(8−j)(1−t)^j or by the replay below. The parity is h at every point. Affine changes of coordinates preserve the Walsh divisibility and transport this witness.

The same result is sharp for a rank-eight quadratic constant on a free radical of dimension s on the 120-point core side: **10·2^s** corrections, counting all exterior points. Restrict to each parallel nondegenerate eight-flat for the lower bound, and tensor the explicit lift with the constant vector on the radical for equality. On the 136-point core side the lower bound likewise becomes 11·2^s.

## Exact replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=Array.from({length:256},(_,i)=>i), w=[-2,-18,15,-1,0,0,1,1,2];
const h=x=>((pop(x)*(pop(x)-1)/2)&1);
const B=(x,y)=>(pop(x)*pop(y)+pop(x&y))&1;
const S=V.filter(x=>[0,1,8].includes(pop(x)));
for(const y of V)if((w[pop(y)]&1)!==h(y))throw Error("parity");
const W=V.map(x=>V.reduce((a,y)=>a+(pop(x&y)%2?-1:1)*w[pop(y)],0));
if(W.some(s=>s%64))throw Error("Walsh divisibility");
for(const a of V)for(const b of V)if(B(a,b)&&
 new Set(S.map(x=>B(a,x)+2*B(b,x))).size!==4)throw Error("blocking");
console.log(Array.from({length:9},(_,i)=>W[(1<<i)-1]));
```
