# Two visible wall failures can cost fewer cap-two contacts than one

Fix width r≥1 in the cap-two strip. After a reset and before the next odd wall tick, the eligible right contacts and visible left-wall height-two flags have the causal Pascal transfer of [the first-hit proof](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02). [The block inversion](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc) prevents complete cancellation; [the all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/37d2053dff357de76e1c29bc5491c8eb5ec07354) identifies the submask reads. Here we price *selective* cancellation: how many eligible contacts produce one or two observed flags, with no unobserved tail in the block?

**Result.** Write b=popcount(r) and let τ be the length of the longest consecutive run of ones in the binary expansion of r. If the last flag has at least r further zero wall flags in the same parity-zero block, one isolated flag costs exactly 2^b eligible contacts. A block with exactly two flags costs at least
```
2^(b−τ+1)
```
eligible contacts, sharply. The flag spacings attaining equality are exactly d=2^j where bit j is the least significant bit of a length-τ run. For r=7, eight contacts produce one flag, but two contacts can produce a pair of adjacent flags. At r=13, one costs eight, while four contacts can produce flags four ticks apart (and only that spacing attains four). These counts concern the driven cap-two model, neither a prime occurrence nor a global wall-failure bound.

## Aligned inverse and the end guard

In a wall parity-zero block [a,h) after the initial term has expired (or immediately after the previous parity-one reset), align the wall output by shifting it left r rows: let Y_i=Z_0(a+r+i), X_i=Z_r(a+i), 0≤i<h−a−r. All flagged contacts in this aligned interval are eligible. The first-hit law over F₂ in this block is
```
Y(z) = X(z)/(1+z)^r  (mod z^(h−a−r)).
```
This is the binomial generating function before the endpoint, since the coefficient from age r+d is binom(r+d−1,r−1). The inverse is multiplication by (1+z)^r, not another propagation estimate. If at least r output rows remain after the last nonzero coefficient, no coefficient of the recovered contact polynomial is cut off. Without this guard, the terminal block can simply truncate part of the inverse and make sparse outputs cheaper.

The [marked four-vertex chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) supplies the binary gate at each factor: for every bit j of r that is one, replace u(t) by u(t) XOR u(t−2^j). Retain the labels for the two delays. Forgetting these marks does not retain the input ports; the dyadic case merely has one such factor. The square overlap below counts labels that occur in both translated gate outputs. A double-one becomes zero parity, but its two causative marks are not geometrically absent.

## Exact overlap and all maximizing spacings

Let B={j:j is a binary submask of r}; Lucas gives |B|=2^b. For a pair of flags with spacing d>0, the support of contacts is the symmetric difference of B and B+d (up to a translation), of size 2(|B|−|B∩(B+d)|). For a single flag the support is just B.

If j=v₂(d) is not an active bit of r there is no overlap: the j-bit of a submask is zero while adding d flips it, with no carry from below. Otherwise let k be the first zero bit above j in r, put m=2^(k−j), and split a submask into its low bits below j, a free middle digit v∈[0,m), and its high submask above k. Bit k is zero. Write d/2^j=2m q+a with 0<a<2m odd and q≥0. The low bits are unchanged.

- If a<m, then v+a<m is necessary and sufficient to keep bit k zero. A fraction (m−a)/m of middle digits remains, and the high submask is shifted by q.
- If a>m, then v+a≥2m is necessary and sufficient. A fraction (a−m)/m remains, and the high submask is shifted by q+1.

Both fractions are ≤1−1/m. In the second case, and in the first case with q>0, the high shift is positive, so a finite nonempty high set cannot all stay in the set: a strict loss. Thus within the j-class equality with the upper bound is possible only if a=1 and q=0, i.e. d=2^j; then all high digits are retained. Maximizing m over active j selects exactly the starts of longest one-runs. Substituting gives the contact count above.

With a synthetic even reservoir and zero initial interior, an arbitrary finite boundary contact word may be driven (or realized over a finite all-even Pascal region by triangular inversion of successive boundary reads). The indicated flag polynomials with trailing guard are therefore attainable in the model. For actual primes the parity reset, cap, and selection of contact words remain arithmetic issues.

## Atlas draw and replay

[Massey–Costello–Justesen, Polynomial Weights and Code Constructions](https://orbit.dtu.dk/en/publications/polynomial-weights-and-code-constructions/) supplies broader repeated-root weight retention. The result here asks for a different exact weight: a prescribed two-term wall output times one Pascal row, with all minimizing spacings. The [dyadic wall atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-pascal-wall-exact-driver-weights.md) optimizes driver density rather than these two-mark collisions. The [cyclic retirement atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-staircase-phase-xor-retirement.md) uses phase composition but does not apply the end guard of a finite zero block. The general conclusion is that counts of visible flags do not order the number of right-hand contacts.

The replay exhausts 32,895 width–spacing pairs through width 255 and checks 148,800 inverse reads against literal strip evolution:

```js
const subsets=r=>Array.from({length:r+1},(_,j)=>j).filter(j=>(j&r)===j);
function runs(r){const a=[];for(let j=0;j<32;){if(!((r>>>j)&1)){j++;continue;}let k=j;while(k<31&&((r>>>k)&1))k++;a.push([j,k-j]);j=k;}return a;}
let pairChecks=0,inverseChecks=0;
for(let r=1;r<=255;r++){
 const b=subsets(r), set=new Set(b), a=runs(r),tau=Math.max(...a.map(x=>x[1]));
 let best=Infinity, dmin=[];
 for(let d=1;d<=r+1;d++){
  const count=2*(b.length-b.filter(x=>set.has(x+d)).length);
  if(count<best){best=count;dmin=[d];}else if(count===best)dmin.push(d);
  pairChecks++;
 }
 if(best!==2*b.length/2**tau||String(dmin)!==String(a.filter(x=>x[1]===tau).map(x=>2**x[0])))throw Error(r);
}
let seed=30;const bit=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>26)&1;};
for(let r=1;r<=31;r++)for(let k=0;k<100;k++){
 const rows=64, x=Array.from({length:rows},bit);let u=Array(r).fill(0);const y=[];
 for(let j=0;j<rows;j++){y.push(u[0]);const v=u.concat(x[j]);u=u.map((b,i)=>b^v[i+1]);}
 for(let s=0;s+r<rows;s++){
 const result=subsets(r).reduce((p,j)=>p^(y[s+r-j]||0),0);if(result!==x[s])throw Error([r,s]);
 inverseChecks++;
 }}
console.log({pairChecks,inverseChecks});
```
