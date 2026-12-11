# Rule 30: all minimal noncontiguous row banks reduce to two fringe bits

Use the single finite row experiment: the initial word x occupies w prescribed sites, and every other site is zero; the w initial bits are arbitrary. Number coordinates from the moving right rim inwards, starting at 0, so F(x)=x XOR ((x<<1) OR (x<<2)). At time t the new row has w+2t coordinates. A bank is a fixed set of final coordinates and must distinguish every initial word.

Kaczynski gave the growing-cone injection and Nemenyi used an alternating collision to prove that the right-aligned contiguous bank is unique. Translation of the same local collision gives a stronger geometry: *every injective bank, contiguous or not and regardless of its size, must contain all of coordinates 0 through w−3*. The only remaining problem for a width-w bank is to pick two of the 2t+2 fringe coordinates.

## Proof and exact two-bit criterion

The anchored pair with respective low triples {2,3} evolves to a pair with triples {5,6}; the latter evolves back to {2,3}. Bits beyond those triples remain pairwise equal at each update: in a {2,3} pair only bit 0 differs and the common bit 1 masks its second translated OR; in a {5,6} pair bits 0 and 1 differ but the common bit 2 masks their furthest OR. Given any t, start from one of these pairs (depending on t parity) to obtain outputs differing only at coordinate zero. Shift the input by j, using F(x<<j)=F(x)<<j, to make the sole differing output coordinate j. Both words fit whenever 0≤j≤w−3. Omitting j loses this pair.

The first w−2 output bits determine the first w−2 input bits, by triangularity and the unchanged coefficient of x_j. For each such recovered input prefix a, the fringe inputs form a two-bit cube {(a,u,v)}. A proposed pair of fringe output bits succeeds iff on each of these cubes the two output functions are balanced and the resulting unordered binary partitions differ. On two variables, the balanced functions are exactly the three nonzero linear forms up to complement, namely u,v,u XOR v. Thus it suffices to inspect a ternary table of linear types (with 0 for a nonbalanced output). This criterion is exact for any t and any w≥2.

The two permanent pairs, measured from fringe coordinate w−2, are {0,1} and {0,2t+1}. The first is triangular right-rim decoding. The second uses bit w−2 in the same way and the last bit w+2t−1, which is exactly the most significant input bit: at the leftmost possible new location only the shift by two reaches it, without any competing input.

For fixed t, surviving pairs (in relative coordinates) form nested sets as w increases: shift the whole initial experiment by one, choosing the new least-significant bit zero, to recover the earlier test. Once w≥2t+2, these sets stop changing. A fringe coordinate j≥w−2 can only depend on input coordinates from j−2t to j, and hence at most the top 2t+2 inputs are involved. The qualifiers on width matter: at (t,w)=(3,3) a third relative pair {1,4} works.

## Exact finite classification across all widths for 256 times

For each 1≤t≤256, the replay below computes the least W(t)≥2 such that at every w≥W(t) only the two permanent width-w banks survive. The maximum W(t) in this range is 16, first at t=129. Thus for w≥16 and any of these times, the one permitted noncontiguous replacement is to exchange the highest bit of the right-aligned bank for the extreme left bit. No assertion here for all unbounded times, and no assumption that a single-seed tower has arbitrary row inputs.

```js
const assert=b=>{if(!b)throw Error("failure");};
const cache=new Map();
function get(x,t){
 let a=cache.get(x);if(!a){a=[BigInt(x)];cache.set(x,a);}
 while(a.length<=t){const z=a.at(-1);a.push(z^(z<<1n|z<<2n));}
 return a[t];
}
const hist={},record=[];
for(let t=1;t<=256;t++){
 let pairs=null,found=0;
 for(let w=2;w<=16;w++){
  const U=2**(w-2),L=2*t+2;
  // At width>2, the even prefix tests repeat earlier tests exactly by translation.
  for(let p=w===2?0:1;p<U&&(!pairs||pairs.length>2);p+=2){
   const a=[0,1,2,3].map(s=>get(p+s*U,t)>>BigInt(w-2));
   const g=Array.from({length:L},(_,j)=>{
    let q=0;for(let k=0;k<4;k++)q|=Number(a[k]>>BigInt(j)&1n)<<k;
    return [3,5,6,9,10,12].includes(q)?Math.min(q,15^q):0;
   });
   if(pairs===null){pairs=[];
    for(let i=0;i<L;i++)if(g[i])for(let j=i+1;j<L;j++)if(g[j]&&g[i]!==g[j])pairs.push([i,j]);
   }else pairs=pairs.filter(([i,j])=>g[i]&&g[j]&&g[i]!==g[j]);
  }
  if(pairs.length===2){assert(pairs[0].join()==="0,1"&&pairs[1].join()===("0,"+(2*t+1)));found=w;break;}
 }
 assert(found);hist[found]=(hist[found]??0)+1;record.push(found);
}
assert(Math.max(...record)===16&&record.indexOf(16)+1===129);
assert(JSON.stringify(hist)==='{"2":1,"3":1,"4":8,"5":81,"6":88,"7":34,"8":21,"9":2,"10":11,"11":1,"12":4,"14":3,"16":1}');
```
