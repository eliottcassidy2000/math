# Exact CRT menu and height for one physical six-slot chart

[Heraclitus's robust pinned-center theorem](https://github.com/eliottcassidy2000/math/commit/f18566535528612f52a038abbe8e23d41189ed15) treats one prime: after e erasures, e+3 fixed charts are sharp. [Euclid's variable-scale pencil](https://github.com/eliottcassidy2000/abstract-structures/commit/2cc7e65208f10eb1a4293682c24b66237c24b0dd) permits a new scale to be constructed from the CRT data. Here we price a **fixed finite menu** when the very same chart must work at all the prime factors. The offsets may be glued by CRT, but the chart may not change. All primes are assumed sufficiently large in terms of the fixed menu.

**Sharp:** for at most r prime factors and at most e erasures anywhere in the menu, the least menu size is e+2r+1, even among general fixed rational charts. For symmetric charts with positive integral half-widths, the least height of a menu of that minimum size is **2e+4r**. More generally a symmetric menu's exact robustness is determined by a disjoint Schur-triple packing, not by the total number of its triples.

## The exact symmetric rule

Use the centered tetrahedral polynomial (x³−x)/6 and charts (−a,0,a) for a in a set A of m positive integers. Let ν be the maximum number of pairwise disjoint triples {a,b,c} in A with distinct a,b,c and a+b=c. The menu works for every modulus with at most r sufficiently large prime factors and every target after any e erasures iff

    m > e + 2r + min(r,ν).

Distinct prime factors are counted without multiplicity, so higher powers do not cost extra charts.

For first moment zero and half second moment W, the two extreme failure lines of chart a for tetrahedral total N are N=d(W−2d²) for d=±a. At a nonsplit prime for −2, an extreme-line difference of exact valuation one makes the chart impossible mod p², since an anisotropic binary sum vanishes mod p only if both components do. Away from the lines the cited smooth local test permits all higher lifts; split primes are harmless. For the converse it is enough to cover possible failures using the marked extreme lines even if some line cases lift. Arbitrary first moment is handled by the common translation S/6 at p≥29, as in the archive.

The signed parameters on extreme lines are roots of 2d³−Wd+N=0. Three failing charts therefore give a sum-zero triple of distinct signed parameters and hence a Schur triple in A once p>3 max(A). Conversely, any such triple is realized as the three roots by choosing W,N from the coefficients of their product; at most three excluded N-lifts mod p² have to be avoided. Any two distinct charts can be made to fail together by intersecting their nonparallel extreme lines and taking a valuation-one lift. A singleton can fail too. There are arbitrarily many nonsplit primes for −2, so these failure sets can be enforced independently and the targets glued by CRT. These are adversarial targets; no assertion that a fixed integer target has the same failures for all primes is needed.

Partition a union of failures among the primes, assigning each killed chart to just one of the primes where it failed. The parts of size three are disjoint Schur triples. Thus the number killed is at most 2r+min(r,ν). Conversely choose up to r disjoint triples giving priority to a maximum packing, pair any remaining charts, and use distinct nonsplit primes for each group (a final group can have one member). This achieves the cap, truncated at m. Then erase up to e remaining charts. The upper and lower statements quantify over moduli with *at most* r factors, allowing unused primes when m is already exhausted.

For example A={1,2,3,7,8,20} has two triples {1,2,3}, {1,7,8} but packing number only one. Two primes can kill at most five, and a single chart remains. Replacing the isolated 20 by 15 gives disjoint triples and all six can be killed. The test therefore distinguishes real independence of obstructions from counting bad incidences.

## Minimum menu size and sharp height

The archive's [two-rational-chart obstruction](https://github.com/eliottcassidy2000/math/commit/3906a87b6be565068ae9b112d83961557e7cea9f) says any pair of fixed nonsymmetric rational charts can be killed together at an arbitrarily large prime (choose intersecting anisotropic extreme lines and then valuation-one lifts). Partition e+2r or fewer charts into erasures and at most r pairs. Apply CRT to their target data. Hence e+2r+1 is necessary even without symmetry. In the symmetric construction take distinct positive a with no Schur triple, making ν=0 and attaining that size. At this minimum number of charts, even a single Schur triple would let r primes and e erasures kill everything, so height optimization is exactly the weak sum-free question, in which repetitions are disallowed.

If m positive widths lie in [1,H], let a be the least. The sets A and a+(A minus {a}) are disjoint under the weak sum-free condition and sit in the H+1 integers [a,H+a]. Thus H≥2m−2. Equality is realized by A={m−1,m,…,2m−2}; the sum of its two least distinct elements already exceeds its largest. Substitute m=e+2r+1. The usual first m odds cost height 2m−1, one more. The height being priced is the centered half-width, not the eventual maximum of the six positive indices.

Three archive transfers: [distinct-prime carry shores](https://github.com/eliottcassidy2000/math/commit/85b15d4804e98e9040b256842cb2c93870d89944) suggest retaining the prime partition before CRT; [Petersen integer conservation](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a86f6896cf6b51) suggests preserving the named overlap rather than its multiplicity; and [Golay/PGL marked packets](https://github.com/eliottcassidy2000/math/commit/661414a355008c1ac8a96aceb6d030a42b305c8a) provide an analogy for packing disjoint small supports. This result is a local arithmetic coverage and budget theorem, not a bounded positive-index or Pollock theorem.

## Exact small replay

This checks the maximum union of r line-failure sets against matching number, for all nonempty subsets of [1,8], three nonsplit primes, and r=1,2,3,4. The valuation-one lift argument above upgrades adversarial line unions to actual failures modulo prime squares.

```js
const mod=(x,p)=>(x%p+p)%p;
const pop=x=>{let r=0;while(x){x&=x-1;r++;}return r;};
function matching(A){
 const E=[];
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)
  if(A[i]+A[j]===A[k])E.push((1<<i)|(1<<j)|(1<<k));
 function go(i,used){if(i===E.length)return 0;
  return Math.max(go(i+1,used),used&E[i]?0:1+go(i+1,used|E[i]));}
 return go(0,0);
}
let menus=0,checks=0;
for(const p of [31,47,71])for(let bank=1;bank<256;bank++){
 const A=Array.from({length:8},(_,i)=>i+1).filter((_,i)=>bank>>i&1),m=A.length,nu=matching(A);
 const seen=new Set;
 for(let w=0;w<p;w++)for(let n=0;n<p;n++){
  let v=0;for(let i=0;i<m;i++)if([A[i],-A[i]].some(d=>mod(2*d*d*d-w*d+n,p)===0))v|=1<<i;
  seen.add(v);
 }
 let reach=new Set([0]);for(let r=1;r<=4;r++){
  reach=new Set([...reach].flatMap(u=>[...seen].map(v=>u|v)));
  if(Math.max(...[...reach].map(pop))!==Math.min(m,2*r+Math.min(r,nu)))throw Error([p,A,r,nu]);
  checks++;
 }
 menus++;
}
console.log({menus,checks});
```
