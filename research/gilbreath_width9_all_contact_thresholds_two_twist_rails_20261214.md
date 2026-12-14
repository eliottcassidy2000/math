# Width nine: the complete pair-read density staircase from four contacts onward

The [two-rail seven-contact result](https://github.com/eliottcassidy2000/math/blob/4b7c8d7fdbcb36be707fb24e6a3d2dc465fea1ad/05-knowledge/results/kaczynski_gilbreath_twisted_rails_two_digit_and_width9_seven_20261214.md) leaves open what happens at eight and further contacts. Two types of rail suffice for every fixed larger budget. The key is to keep the *asymmetry* of the two directions of the twist.

Take the width-nine binary paired-read model: raw positions form a vector y of length n, contacts are the first n coefficients of G y with G=(1+z)^9=1+z+z^8+z^9 over F₂, and a read is a raw bit or the XOR of two raw bits. For every fixed t≥4 let h=floor(t/4)+1. The optimal asymptotic number of reads per position for distinguishing zero from every nonzero tape of at most t contacts is exactly
```
(h−1)/h.
```
The lower bound holds for adaptive detection. The fixed recovery density for at most q contacts is the same formula with t=2q, for q≥2. In particular eight through eleven contacts require two-thirds, and twelve through fifteen require three-quarters.

**Lower bound.** On the all-zero transcript make a component for each connected group of equality reads; a raw read pins its component to zero. Toggling a free component of size s creates a nonzero contact tape (G is lower triangular with diagonal 1). Its contact weight is at most 4s, even when the rightmost part is truncated. For t≥4(h−1), every free component must therefore have at least h vertices. There are at most floor(n/h) free components. Each read contributes at most one constraint, so at least n−floor(n/h) reads are required. Taking the difference of two sparse tapes gives the same bound for fixed recovery, since any support of at most 2q splits into two supports of size q or less.

**Two directional constants.** In each 16-slot block let π multiply positions by 3, and let π⁻¹ multiply by 11. If |Gf|=2 then f is a translated length-eight consecutive payload repeated in strides of 16, by the weight-two factorization in the cited proof. For these f the exact minima are
```
min |G π f| = 10;         min |G π⁻¹ f| = 6.
```
For l repeated blocks it suffices to evaluate l=1,2. After a fixed phase shift, the end payload blocks are fixed and the middle l−1 blocks for l≥2 are identical. Multiplication by G has dependence only across adjacent 16-blocks. Thus l≥2 adds l−2 copies of one output block to the l=2 weight, never lowering it. The 16 phases by two lengths are checked exactly in each direction below. This is a direct binary convolution in the spirit of [Martin–Odlyzko–Wolfram](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf); the comparisons themselves are not spatial automaton updates.

**Upper bound for every h.** Use h rails of equal payload length divisible by 16, each with nine pinned zero guards. Compare each payload to the first by a fixed matching. There are ceil(h/2) identical copies of f, and floor(h/2) copies of πf. If neither return has weight two, every return has even weight at least four and their sum is at least 4h. If f has weight two, the sum is at least 2 ceil(h/2)+10 floor(h/2)≥4h. If πf has weight two, the sum is at least 6 ceil(h/2)+2 floor(h/2)≥4h. A singleton f achieves 4h exactly, since both twists keep it a singleton. Guards separate the polynomial images, so these are actual contact weights. The h−1 matchings and bounded guards read at density (h−1)/h. Singletons certify the precise distance of this bank, while the free-component argument rules out any cheaper architecture.

```js
for(const a of [3,11]){
 let m=Infinity;
 for(let i=0;i<16;i++)for(let l=1;l<=2;l++){
   let S=new Set;
   for(let j=0;j<l;j++)for(let k=0;k<8;k++){
     const b=i+16*j+k, v=16*Math.floor(b/16)+(a*b)%16;
     for(const g of [0,1,8,9]){
       const x=v+g;
       if(!S.delete(x)) S.add(x);
     }
   }
   m=Math.min(m,S.size);
 }
 if(m!==(a===3?10:6))throw Error(m);
}
```

Scope: a sharp sparse binary tape result. It does not assert that a real prime-gap patch has a given number of contacts, nor change the unresolved prime-3 wall problem.
