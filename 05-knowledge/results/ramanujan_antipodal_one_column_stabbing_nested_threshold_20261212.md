# Nested antipodal row pairs have an exact interval-stabbing threshold

**PROVED in the marked one-column model** for every noncrossing pairing of antipodal rows, and more generally for the closure of common-cut row blocks under concatenation and adding an enclosing pair. If the matching has d pairs and its intervals need τ stabbing positions, the first signed one-column motif has exactly d+τ+1 vertices (d+τ rows plus its column). The same formula for unrestricted row pairings passes every matching through six axes, **11,464 pairings**. No full higher-column threshold or deterministic unmarked result is claimed.

## 1. The local lower bound is an interval hitting problem

Use [Weil's ordered row read](https://github.com/eliottcassidy2000/math/commit/3613c9fd7b3c0a971249723ad674abdf715fe01b). In the free algebra on A=(z₊+z₋)/2 and B=(z₊−z₋)/2, a row s i contributes 1+A+s x_i B. The full parity coefficient distinguishes the two signed column populations. Normalizing or changing the sign convention only multiplies this coefficient by a nonzero scalar.

Every axis selects exactly one B in the full parity coefficient. Fix the positions of the selected As. If neither endpoint of a pair is selected as A and both endpoints are in the same chamber between those As, the two signed B choices are indistinguishable and cancel. Thus every closed pair interval needs an A, either at its own endpoint or strictly inside it. The number of As is at least τ, the minimum number of positions hitting every closed pair interval. Equivalently τ is the maximum number of pair intervals disjoint as sets of positions: greedily select the right endpoint of the earliest-finishing not-yet-hit interval and repeat. The selected witness intervals are disjoint and no hitting set takes fewer positions.

## 2. A containing shell costs one B and no extra A

For a row diagram D, denote its full parity coefficient by G_D. **Keep this polynomial, not just its first degree.** Concatenation on disjoint axes gives an ordered product. Its lowest homogeneous term is the product of the lowest terms and cannot vanish: the free associative algebra has no zero divisors, as seen by the leading words in a compatible order. The hitting numbers add for disjoint consecutive blocks.

Enclose any nonempty D by a single new pair, with positive opening row. The new parity polynomial is

    B G_D (1+A) − (1+A) G_D B.

If the leading homogeneous term is g, the candidate leading term becomes [B,g]. Every g from a nonempty diagram has at least one A in each monomial (the empty separator case cancels). Hence it cannot commute with B: among its surviving monomials choose the least number of initial Bs before the first A. In gB that number is unchanged, in Bg it increases by one, so [B,g] is nonzero. The first degree increases by exactly one. Adding an enclosing interval to a nonempty diagram does not change τ, since any existing hit is already inside the shell.

For an empty interior, G=1 and the first term instead is BA−AB, giving the necessary extra A and τ=1. Every noncrossing matching is built by concatenating such enclosed blocks, since the mate of its first row cuts off a diagram with no outgoing pair. Induction proves the threshold, and the same product/enclosure argument bootstraps any common-cut block (whose τ=1 and whose nonzero leading word is shown by Weil). In the strictly noncrossing case τ is the number of innermost pairs; their intervals are disjoint, and their endpoint marks hit all ancestors. At that degree the entire leading polynomial is obtained by ordered products of BA−AB at the leaves and commutator with B at containing vertices. This nested recursion is an explicit word read, not merely a count of shapes.

The row interval is what selects the operation: juxtaposing two modules multiplies the words and adds hitting numbers, whereas nesting adds a commutator and no extra separator in a nonempty interior. This keeps the row frame separate from the column sign, as motivated by the old [March S178 cut/cycle computation](https://github.com/eliottcassidy2000/math/commit/2afd66bf44426946de827bdab26d75d044eb105c), which distinguished even-graph data from the score read rather than treating all quotient data as interchangeable. Its detailed bit-decomposition script does not imply the ordered motif calculation here. It is also a typed composition/retention example alongside the [archived f/g charts](f_g_tournament_platonic_three_to_five_20261208.md), not a reassignment of the symbols.

## 3. Finite boundary and decisive open test

The attached exhaustive test expands just the coefficient with τ As, with four local choices per axis (choice of B endpoint and optional A at the other). Across all pairings in orders 1,…,6, this coefficient was always nonzero; sign choices at opening endpoints multiply the polynomial by a common sign and need not be replayed. Outside the proved closure class, the first potential obstruction is cancellation *between* minimum hitting sets. The chamber argument only controls a fixed set of A locations, so it cannot rule out that cancellation. A proof of a sign-coherent extreme word would give the unrestricted equality; a witness beyond six must have actual zero coefficient in every word at the lower-bound degree. This one-column test is separate from a multicolumn circuit or an unmarked deck.

```js
function* pairs(I){if(!I.length){yield [];return;}for(let j=1;j<I.length;j++)for(const z of pairs([...I.slice(1,j),...I.slice(j+1)]))yield [[I[0],I[j]],...z];}
function calc(P){
 const d=P.length,H=new Int32Array(1<<(2*d+1));let end=-1,t=0;
 for(const [a,b] of [...P].sort((x,y)=>x[1]-y[1]))if(a>end){end=b;t++;}
 function rec(i,A,B,v,k){
  if(i<d){const [a,b]=P[i],x=1<<a,y=1<<b;
   rec(i+1,A,B|x,v,k);rec(i+1,A|y,B|x,v,k+1);
   rec(i+1,A,B|y,-v,k);rec(i+1,A|x,B|y,-v,k+1);return;
  }
  if(k!==t)return;
  let word=1,z=A|B;
  while(z){const low=z&-z;z^=low;word=word*2+Number((A&low)!==0);}
  H[word]+=v;
 }
 rec(0,0,0,1,0);return [t,H.some(Boolean)];
}
let stats=[];
for(let d=1;d<=6;d++){
 let c=0,off=0;
 for(const P of pairs(Array.from({length:2*d},(_,i)=>i))){const [t,yes]=calc(P);c++;if(!yes){if(!off)console.log({d,p:P,t});off++;}}
 stats.push([d,c,off]);
}
console.log(stats);
```
