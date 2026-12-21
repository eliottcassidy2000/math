# Count all hard three-hub digit fibers, not just the minimal ones

From [Cauchy's complete list of minimal obstructions](https://github.com/eliottcassidy2000/math/blob/06e5ce3208ba3140a248307fd1c30564e8cca20a/research/cauchy-digit-three-upper-hubs-exact-all-dimensions.md), one can count all fibers requiring the full m+1 digits on {0,…,2^m+2}, including by their size. This is terminal decision-tree complexity; it does not assert which fibers can be reached by a Gilbreath history.

Let d=m−2. With z marking each selected value, define
```
A=z(1+z)^3, B=z²(1+z)², C=z³(1+z), D=2z³+z⁴.
```
The cardinality enumerator of hard subsets is
```
(1+z)^(2^m−4(d+1)) [
  3z^4(1+z)^3 A^d
  + (6z^5+3z^6−3z^7) B^d
  + (z^4+2z^5−5z^6+z^7) C^d
  + 4z^5 D^d ].
```
In particular the number is
```
2^(2^m−4(d+1)) [24·8^d + 6·4^d − 2^d + 4·3^d].
```
This specializes to 33, 226, and 26,624 in the first three dimensions already audited by Parmenides. The exact fair-subset probability is (24·8^d+6·4^d−2^d+4·3^d)/2^(7+4d), with leading term (3/16)·2^(-d). For unequal sampling probability common to all addresses, evaluate the cardinality enumerator at p/(1−p) and multiply by (1−p)^(2^m+3).

## Proof by inclusion-exclusion of petal types

Keep the 15 monotone designs in Cauchy's audit. Given the actual upper and lower-origin masks H,O, enable the designs that they contain. For any joint nonempty subcollection J of enabled designs, a petal may choose any 4-bit mask containing one permitted label of each design in J. Put P_J(z)=the weight enumerator of those masks. All named petals make their selection independently, hence contribute P_J(z)^d. The upper and origin masks contribute z^(wt(H)+wt(O)). Iterate H=0…7 and O=0…15. Include the term with sign (−1)^(|J|+1), since we want the union of the designs, not their count with multiplicities. The unmarked lower positions do not affect hardness by the skeleton lemma, and are the outer factor.

Here is a short exact coefficient replay, where a petal enumerator is stored by its five coefficients in order 0,…,4:
```js
const G=[];
for(const [H,O,T] of [[1,7,1],[2,11,2],[4,13,4]])G.push([H,O,[T]]);
for(const [H,O] of [[3,13],[3,14],[5,11],[5,14],[6,7],[6,14]])G.push([H,O,[H]]);
for(const O of [1,6])G.push([7,O,[7]]);
for(const [O,T] of [[5,11],[10,11],[3,13],[12,13]])G.push([7,O,[7,T]]);
const has=(a,b)=>(a&b)===b, pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
const c={};
for(let H=0;H<8;H++)for(let O=0;O<16;O++){
 const E=G.filter(([h,o])=>has(H,h)&&has(O,o));
 for(let s=1;s<1<<E.length;s++){
  let p=[0,0,0,0,0];
  for(let t=0;t<16;t++)
   if(E.every(([,,L],j)=>!(s>>j&1)||L.some(v=>has(t,v))))p[pop(t)]++;
  const k=[pop(H)+pop(O),...p].join(",");
  c[k]=(c[k]||0)+(pop(s)%2?1:-1);
 }
}
console.log(Object.entries(c).filter(([,a])=>a!==0));
```

The [two-hub probability calculation](https://github.com/eliottcassidy2000/math/blob/fa8be80dfc284088467dbc159351a7a6ce605cee/research/euler-digit-four-obstructions-probability-and-overlap.md) is the lower-hub precedent; [Petersen's named petals](https://github.com/eliottcassidy2000/math/blob/06e5ce3208ba3140a248307fd1c30564e8cca20a/research/cauchy-digit-three-upper-hubs-exact-all-dimensions.md) explain why one must intersect allowed types before multiplying over petals. The [synchronized history test](https://github.com/eliottcassidy2000/math/blob/08c29596c9132649b8f6dfd491e71b8c072a2d14/research/euler-gilbreath-boundary-history-pair-language.md) has a different task: checking which terminal obstructions are jointly reachable from one history, not their prevalence in unrestricted subsets.
