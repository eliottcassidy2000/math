# The stride-six rail wraps twice: exact savings in the standard bank

The [six-step deletion rail](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md) has unrestricted exact repair cost 2k+1 through k=75. Its *construction* continues up to k=225 (order 226 modulo 452) and admits two later savings. Let the standard bank be the two explicit foreign tiles per deleted site plus the final lane-5 patch. The smallest sub-bank that still repairs the chain has:
- 2k+1 tiles through k=108;
- 2k tiles from k=109 through k=225, except at k=171;
- 341 tiles (2k−1) at k=171.

These give unrestricted upper bounds after 75, not unrestricted equality. The trimmed bank moreover cannot be improved by replacing any two retained tiles with one arbitrary foreign tile, verified for all 225 starts. This extra statement compares to genuinely new types/addresses, not just to sub-banks.

## Which marks pay for the savings?

At site x the standard types (5,x) and (1,x+9) cover the six central lanes, while (5,x) covers lane 5 at the preceding site and (1,x+9) lane 7 at the next site. Here and below the types are zero-indexed. The named prefix pays for lane 7 at the first site 6. At the other end, type 1 based at x+9 also hits lane 5 at x+196. The difference 196 equals 6·108 modulo 452, so the last lane-5 site first has this second witness at k=109. The final patch may then be dropped.

At k=171 the terminal site is 122. The prefix pays for lane 6 at 122; the type-5 tile based at 318 covers lane 3 there; the remaining lane-7 hit of the terminal type-1 tile is at 128, which has not yet been deleted. These are the only three jobs that type-1 tile could still have after its accompanying type 5 covers the other central cells and after its long wrap to lane 5 at 318 is covered by the next site. Therefore (1,131) can be dropped together with the patch. Once 128 is deleted, its lane-7 requirement returns. The replay checks all marks directly rather than inferring this from the number of overlap contacts.

## Why the finite certificate proves both restricted claims

A tile with a private required cell in the untrimmed bank cannot be removed in *any* sub-bank. The replay identifies all tiles without such a witness, and checks that all of them can be deleted together. In the trimmed bank every tile still has a private required cell. For a candidate new tile to pay for two deletions, it must first hit every private required cell of both deleted tiles. For any such pair the only other cells at risk have multiplicity two and are covered by both deleted tiles; the replay checks those exact addresses too. No pair passes. This is the same distinction between a total and a named cut that appears in the [166-row complement mixing certificate](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md), without assuming the same cut model works for arbitrary tiles.

Archive inputs: the [circulant clock](https://github.com/eliottcassidy2000/math/commit/77e5db22dbc0bc680297e1c529815eb462131d30) supplies the orbit-period view; the [integer-rung matching obstruction](https://github.com/eliottcassidy2000/math/commit/fdb68479364a38ada267810ebf4f231e128ebe7f) says to retain matched endpoints; the [cycle-rich tournament packing session](https://github.com/eliottcassidy2000/math/commit/76826d1ec7439572adb69532ccd974983b2b363e) is a warning not to count pairwise savings without testing their simultaneous overlap.

```js
const {shift,F}={"shift":[[0,195,193,195,193,391,449,397],[0,250,443,443,443,187,443,449],[0,198,446,189,187,385,187,391],[0,256,0,250,443,187,443,193],[0,2,256,2,250,189,443,195],[0,0,0,256,0,446,443,193],[0,2,0,2,256,198,250,195]],"F":[[],[367],[307,450,300],[57],[],[],[122,327],[6]]};
const N=452, m=x=>(x%N+N)%N;
for(let k=1;k<=225;k++){
 const R=Array.from({length:k},(_,i)=>m(6*(i+1)));
 if(new Set(R).size!==k||R.includes(0))throw Error('site');
 const P=new Set(R.flatMap(x=>F.flatMap((f,j)=>f.includes(x)?[]:[N*j+x])));
 const hit=([i,x])=>shift[i].map((d,j)=>j*N+m(x+d)).filter(y=>P.has(y));
 const B=R.flatMap(x=>[[5,x],[1,m(x+9)]]).concat([[6,m(6*k-198)]]);
 function tally(B){const C=new Uint8Array(8*N);B.flatMap(hit).forEach(t=>C[t]++);return C;}
 const C0=tally(B);if([...P].some(t=>!C0[t]))throw Error('baseline');
 const removable=B.filter(z=>hit(z).every(t=>C0[t]>1));
 const expected=(k===171?[[1,131]]:[]).concat(k>=109?[[6,m(6*k-198)]]:[]);
 if(String(removable)!==String(expected))throw Error('private '+k);
 const A=B.filter(z=>!removable.includes(z)), C=tally(A);
 if([...P].some(t=>!C[t]))throw Error('trimmed');
 const H=A.map(hit), index=Array.from({length:8*N},()=>[]), keys=new Set(A.map(String));
 const privateHits=H.map((h,j)=>{const b=h.filter(t=>C[t]===1);if(!b.length)throw Error('no witness');index[b[0]].push(j);return b;});
 for(let i=0;i<7;i++)for(let u=0;u<N;u++){
  if(keys.has(String([i,u])))continue;
  const h=hit([i,u]), V=new Set(h);
  const can=[...new Set(h.flatMap(t=>index[t]))].filter(j=>privateHits[j].every(t=>V.has(t)));
  for(const [r,j] of can.entries()) for(const l of can.slice(r+1))
   if(H[j].every(t=>C[t]>2||!H[l].includes(t)||V.has(t)))throw Error('two for one '+k);
 }
}
```
