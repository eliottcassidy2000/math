# One more binary digit of a marked difference triangle is an affine Pascal code

**Exact for free positive integer lifts, not for a capped or consecutive-prime tape.** Fix the top row modulo 2^k, for k≥2. Also fix a realizable whole lower-precision board modulo 2^(k−1). A non-top cell is active for the new bit precisely when its fixed residue is 2^(k−2). Write A for the active cells. Then the whole upper-precision board has exactly 2^|A| lifts, an affine binary code after the known lower bits are removed. The left edge has exactly 2^R lifts, where R is the rank of the columns
```
v_(s,j)[d] = binom(d−s,j) mod 2   for d≥s+j, and zero otherwise,
```
one per active cell (depth s, column j), over the n marked depths. Thus R binary sketch bits suffice and are optimal; if only individual signs can be queried, every active sign is necessary. This lifts [Fermat's mod-four sign/sketch split](https://github.com/eliottcassidy2000/math/commit/40fb670899570c3569c8d55a255de74360586c40) by one bit at any depth in precision. The lower board, rather than just its edge, is part of the conditioning.

## Proof

Choose baseline signs compatible with the lower board. Locally, if the two signed choices differ modulo 2^(k−1), exactly one choice is compatible and fixed. Otherwise either sign is allowed in that lower board. Their difference mod 2^k is nonzero precisely at an active cell: twice the incoming difference must be 2^(k−1) rather than zero. Every choice of the free signs is realizable at the fixed top residues. Prescribe the first-row orientations, choose the positive difference row recursively to have the signed inherited residues and remaining orientations, then integrate it from a sufficiently large first top entry in its residue class. This is the finite marked comparison chart, not a bounded magnitude realization.

Write the new upper bit of a cell relative to the baseline as u. A change of either parent by 2^(k−1) flips the next bit under either choice of sign; the coefficient −1 equals +1 in this last binary digit. Hence u_(s,j) = u_(s−1,j) XOR u_(s−1,j+1) XOR b_(s,j), where b is an independent sign flip on A and zero outside A, and u=0 on the top row. Inverting this local equation recovers b from the full board. Unrolling it gives the displayed Pascal columns on the edge. Querying all active signs suffices, and flipping just one unqueried active sign changes the edge at d=s+j, so no deterministic adaptive comparison algorithm can omit one. The rank gives the exact image bit count and a basis for the optimal linear sketch.

The column also has generating series z^(s+j)/(1+z)^(j+1) truncated at degree n. Thus the same first visible depth does not imply the same observable: equal-depth sources can have different tails. Registration of the cell in the triangle matters, not just its endpoint.

## Minimal-width witness that counting visible endpoints fails

Take top residues (3,3,1,4) modulo 8 and fix lower rows (3,3,1,0); (0,2,3); (2,1); (1) modulo 4. The only active cells are (1,1) and (2,0), both first visible at depth 2. At depths (2,3) their columns are (1,0) and (1,1), so R=2, not 1. The four literal positive top rows below have the same top mod 8 and full board mod 4, but realize all four distinct mod-8 edge pairs:
```
(3,3,1,4)   -> (2,1)
(11,3,1,4)  -> (6,5)
(3,3,9,20)  -> (6,1)
(19,3,9,20) -> (2,5)
```
Width 4 is minimal for this effect: at width at most 3 the only potential collision of earliest depths is at the last edge bit, where the columns are identical. A coarser floor or wheel cannot assign these next bits from depth labels alone. This says nothing about how often any lift or sign occurs on actual primes; see [the free-sign screen](https://github.com/eliottcassidy2000/math/commit/10a7544e4c0b31436b040ac0fe42cf9add1c69ff) for a different projection that fixes terminal residues without fixing the entire lower board.

## Replay

Enumerates 315,528 charts and verifies both image counts at 65,256 fixed lower boards. It separately computes the four literal absolute-difference cones.
```js
// Node.js. Enumerate every comparison orientation for small modular cones.
function cone(raw,M,chart) {
 let row=raw.slice(),flat=[...row],edge=[row[0]],p=0;
 while(row.length>1){
  row=row.slice(1).map((x,j)=>(((chart>>p++&1)?-1:1)*(x-row[j])+(M*M))%M);
  flat.push(...row);edge.push(row[0]);
 }
 return {flat,edge};
}
function rank(cols){
 const piv=[];let R=0;
 for(let w of cols)while(w){
  const j=31-Math.clz32(w);if(piv[j])w^=piv[j];else{piv[j]=w;R++;break;}
 }return R;
}
let cases=0,ch=0;
for(const [M,n] of [[4,4],[8,1],[8,2],[8,3],[8,4],[16,3]])for(let q=0;q<M**n;q++){
 const raw=Array.from({length:n},(_,j)=>Math.floor(q/M**j)%M),groups=new Map();
 for(let h=0;h<2**(n*(n-1)/2);h++){
  const {flat,edge}=cone(raw,M,h),low=flat.map(x=>x%(M/2)).join(',');
  if(!groups.has(low))groups.set(low,{boards:new Set(),edges:new Set(),flat});
  const g=groups.get(low);g.boards.add(flat.join(','));g.edges.add(edge.join(','));ch++;
 }
 for(const g of groups.values()){
  let a=n,cols=[];
  for(let s=1;s<n;s++)for(let j=0;j<n-s;j++)if(g.flat[a++]%(M/2)===M/4){
   let w=0;for(let d=s+j;d<n;d++)if((j&(d-s))===j)w|=1<<d;cols.push(w);
  }
  if(g.boards.size!==2**cols.length||g.edges.size!==2**rank(cols))throw Error([M,n,q]);
  cases++;
 }
}
const seen=new Set(),low=new Set();
for(const raw of [[3,3,1,4],[11,3,1,4],[3,3,9,20],[19,3,9,20]]){
 let a=raw,flat=[],edge=[];
 while(a.length){flat.push(...a.map(x=>x%4));edge.push(a[0]%8);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
 low.add(flat.join(','));seen.add(edge.join(','));
}
if(low.size!==1||seen.size!==4)throw Error('literal cone control');
console.log({cases,charts:ch});

```
