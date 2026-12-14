# Count all seed histories with a linear number of jumps

[Euler's residue-interval lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md) compresses the set of current heights after each named residue read to an arithmetic interval, but different heights can have different numbers of original seeds. The [two-boundary mixed carry](https://github.com/eliottcassidy2000/math/blob/1d24c73500ea3098d31014179d4c272f46493657/research/gilbreath_two_boundary_overlap_mixed_carry_actual_primes_20261214.md) explains why keeping the multiplicities can matter when two such independent boundary reads meet.

Fix modulus M≥2, a bounded interval of allowed positive initial seeds in one class, an exact common driver sequence, and one named residue at each depth. For a height y in the current class, let f(y) count initial seeds with that height and that entire residue history. Extend f by zero along the whole class outside the physical heights. On the new class the exact update is

    f_new(0) = f(b)                       if zero is in the chosen output class,
    f_new(y) = f(b-y) + f(b+y)            for y>0 in the chosen output class,

where a term off the old residue class is zero. An old branch survives on the entire positive output grid or on none of it. The two branches can survive together only at the 2-torsion residues (the output equals its negative).

A jump is a nonzero consecutive difference on the ambient step-M grid. For positive consecutive outputs y-M,y, any jump comes from an old jump crossed by a surviving branch. The two preimage segments are on opposite sides of b, and they never reuse an old consecutive edge across different output steps. Therefore this part of the grid contributes at most as many jumps as the old grid. The first nonnegative grid value adds at most one boundary jump; when that value is zero, the following edge may add one more because the tie has one preimage rather than two. So after d steps the exact multiplicity profile has at most 2+2d jumps, or 2+d plus the number of read rows in the zero class. Starting with a finite union of weighted intervals adds only its original jump budget.

No enumeration of seeds is needed. Translate or reflect each constant run, clip to the allowed positive half-grid, merge the two jump lists, and emit the tie separately. This takes O(d²) run-list operations in d steps for one initial interval, independent of its width, with integer arithmetic and one exact driver per step. It answers the exact number of seeds attaining a specified height or crossing a height threshold. Given two independent marked seed intervals feeding the final comparison, their multiplicities can be paired run by run; counting a fixed apex amounts to intersecting translated step-M runs, and the zero apex is counted only once. Actual primes need not realize the full Cartesian product: if labels constrain the joint lift, those constraints must be supplied separately.

Replay: 9,952,956 small two-step updates against explicit enumeration. The calculation is not a bound on a changing prime driver or a proof of the anchored prime wall.

```js
function encode(xs){const a=new Map();for(const x of xs)a.set(x,(a.get(x)||0)+1);return a}
function jumps(a,M){let c=0;const keys=new Set([...a.keys(),...[...a.keys()].map(x=>x+M)]);for(const x of keys)if((a.get(x)||0)!==(a.get(x-M)||0))c++;return c}
let tests=0;
for(let M=2;M<=7;M++)for(let a=1;a<=12;a++)for(let L=0;L<=8;L++){
 const x=Array.from({length:L+1},(_,i)=>a+i*M);
 for(let b=0;b<=50;b++)for(let c=0;c<=12;c++)for(let z=0;z<M;z++){
  const y=x.map(v=>Math.abs(v-b)).filter(v=>v%M===z),Y=encode(y);
  if(jumps(Y,M)>4)throw Error('first fold');
  for(let q=0;q<M;q++){
   const Z=encode(y.map(v=>Math.abs(v-c)).filter(v=>v%M===q));
   if(jumps(Z,M)>jumps(Y,M)+2)throw Error('unbounded jump creation');
   tests++;
  }
 }
}
console.log(tests+' exact updates');
```
