# Exact progression folds have a sharp linear piece budget

The [shared-boundary endpoint rule](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md) preserves holes within a residue class, unlike a min/max interval. Its possible $2^r$ raw branches can be avoided without filling any hole.

**Theorem.** A finite integer set represented by K maximal step-m progression pieces has at most $K+\lfloor(m-1)/2\rfloor$ pieces after one fold $x\mapsto|x-c|$, with c an integer. This one-fold increase is sharp. After r folds its exact representation therefore has at most $K+r\lfloor(m-1)/2\rfloor$ pieces. It can be propagated in $O(rK+mr^2)$ arithmetic operations without scanning the values in a progression.

Translate the input by −c, and pair input residues $a,-a$ modulo m. In each residue, at most one canonical piece crosses the cut between negative and nonnegative integers. A crossing splits into a left and right part; any other piece makes just one image. If both distinct residues in a pair cross, each output residue receives a contribution from both crossings, and both start at the *least nonnegative representative of that output residue*. They therefore merge in both residues, cancelling the two extra pieces. If just one residue crosses, at most one extra piece remains. If a residue is self-opposite, its own two crossing contributions merge: for the zero residue they start at 0 and m (adjacent on the grid); for the possible half-modulus residue they start at the same point. This proves the bound, including m=1 and m=2 where the piece count never increases.

For sharpness at one fold take c=m and, for every $a=1,\ldots,\lfloor(m-1)/2\rfloor$, one two-point progression $\{a,m+a\}$. Its image is $\{m-a,a\}$. The two image pieces are in distinct residues, and different a use disjoint residue pairs. Thus the number of pieces grows by exactly the stated amount. This does not assert that every step in a long run can gain that much.

Within each residue store pieces in increasing order. Split its at-most-one crossing, shift the nonnegative list and reverse the reflected negative list. An output residue gets at most two sorted lists; merge them linearly, coalescing adjacent pieces on the grid. The per-fold work is $O(K_{\text{current}}+m)$; summing proves the operation bound. At the last shared middle, nearest and farthest distances can now be read from the exact piece bank. Any additional constraint tying the two endpoint residues still has to be applied before maximizing over pairs.

For example, keeping separate pieces in the [published hole fixture](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md) gives nine instead of the false ten. The theorem reduces the cost of such exact finite cone tests; it does not replace the missing uniform estimate on actual primes.

Three archive connections: the [May product staircase](https://github.com/eliottcassidy2000/math/commit/82b66aaf7fb142a3f5d7fb470e6a5aef545fd5e1) suggests tracking the two triangular orientations separately; the [June lift-spacing comparison](https://github.com/eliottcassidy2000/math/commit/abc366678e7755a8943aa940afa50494fa5239b4) suggests using the discrete spacing at the cut, not a continuous overlap; the [October Syracuse transfer census](https://github.com/eliottcassidy2000/math/commit/d5482d1959b927135bf755b1c1c3af45cdbb9b72) suggests merging exact boundary states after each transfer rather than multiplying the possible words. These are methodological links only.

```js
let tests=0;
function pack(a,m){
 const R=[...new Set(a)].sort((a,b)=>a%m-b%m||a-b),q=[];
 for(const x of R){const t=q.at(-1);if(t&&x-t[1]===m)t[1]=x;else q.push([x,x]);}
 return q;
}
function fold(p,c,m){
 const q=[];
 for(const [a,b] of p){
  const lo=Math.min(b,a+m*Math.floor((c-1-a)/m));
  if(lo>=a)q.push([c-lo,c-a]);
  const hi=Math.max(a,a+m*Math.ceil((c-a)/m));
  if(hi<=b)q.push([hi-c,b-c]);
 }
 q.sort((a,b)=>a[0]%m-b[0]%m||a[0]-b[0]);
 const R=[];
 for(const [a,b] of q){const t=R.at(-1);if(t&&t[0]%m===a%m&&a<=t[1]+m)t[1]=Math.max(t[1],b);else R.push([a,b]);}
 return R;
}
for(let m=1;m<=8;m++){
 const sharp=Array.from({length:Math.floor((m-1)/2)},(_,i)=>[i+1,m+i+1]);
 if(fold(sharp,m,m).length!==2*sharp.length)throw Error("sharp");
 for(let mask=0;mask<4096;mask++){
  const a=Array.from({length:12},(_,i)=>i).filter(i=>mask>>i&1),p=pack(a,m);
  for(let c=0;c<=12;c++){
   const exact=pack(a.map(x=>Math.abs(x-c)),m),got=fold(p,c,m);
   if(exact.length>p.length+Math.floor((m-1)/2)||JSON.stringify(got)!==JSON.stringify(exact))throw Error("fold");
   tests++;
  }
 }
}
if(tests!==425984)throw Error("coverage");

```
