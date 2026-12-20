# Seven anchors are minimal for one uniform elliptic triangle-count wiring

[Shannon's seven-anchor construction](https://github.com/eliottcassidy2000/math/blob/e5ad8a5fd48525d4fe42301ebf751056ed58b2fb/research/shannon-one-triangle-elliptic-four-and-seven-anchors.md) is optimal within the following model: one regular field shore, one fixed labeled tournament on the anchors used at every field size, and each anchor beats a fixed subset of the three endpoint colors (nonzero square, zero, nonsquare). The decoder is given q and the triangle count. The construction does not have to use the same regular shore tournament as q varies. The lower bound does require the *anchor wiring and masks* to be the same for all q; it does not rule out choosing wiring based on q, or Shannon's root-dependent four-anchor scheme.

Use k for the number of nonzero square values and r for the root count. The sizes of the color classes are (k,r,q−k−r). Let S_i be anchor i's subset of colors. A cyclic triangle on one anchor and two shore vertices contributes |S_i|(q−|S_i|)/2 by regularity. For an arc i→j among anchors, triangles with one shore vertex contribute |S_j \ S_i|. Here |S| denotes the number of shore vertices with color in S. The remaining triangle counts are known constants independent of (k,r). Thus, for six anchors, use a multiset of masks and keep only three quadratic coefficients (number of positive, root and negative masks up to complements) and the two linear coefficients from anchor arcs. The constant term depending on q is irrelevant to injectivity. The finite enumeration below rules out every wiring on *actual smooth short Weierstrass models*, not just on hypothetical Hasse-admissible pairs.

After sorting the masks, there are 113,367 distinct multiset/linear-coefficient combinations. Checking the primes 5,7,11,13,19,37,101,197,257 in that order leaves respectively 7448,1802,628,428,296,172,68,4,0 combinations. At 197 the remaining four give just two formulas, interchanged by changing the square/nonsquare color. They collide over F_257 at (r,a)=(0,1),(1,−32) or at (0,−1),(1,32), respectively. A shorter wiring could be padded by transitive sink anchors up to six, so the same calculation rules it out.

## Replay

```js
const qs=[5,7,11,13,19,37,101,197,257], data=qs.map(p=>{
  const squares = new Set(Array.from({length:p},(_,i)=>i*i%p)), seen=new Map();
  for(let a=0;a<p;a++) for(let b=0;b<p;b++) {
    if((4*a*a*a+27*b*b)%p===0) continue;
    let r=0,k=0;
    for(let x=0;x<p;x++){
      const y=(x*x*x+a*x+b)%p;
      if(y===0) r++; else if(squares.has(y)) k++;
    }
    seen.set(k+','+r,[k,r]);
  }
  return [...seen.values()];
});
const counts=qs.map(()=>0);let total=0;
const linear=m=>((m&1)?1:0)-((m&4)?1:0)+64*(((m&2)?1:0)-((m&4)?1:0));
function visit(A,low){
  if(A.length<6){for(let m=low;m<8;m++)visit([...A,m],m);return;}
  const I=Number(A.filter(x=>x===1||x===6).length),
        J=Number(A.filter(x=>x===2||x===5).length),
        K=Number(A.filter(x=>x===3||x===4).length);
  let R=new Set([0]);
  for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
    const U=new Set(),l=linear(A[i]&~A[j]),h=linear(A[j]&~A[i]);
    for(const v of R){U.add(v+l);U.add(v+h);}R=U;
  }
  for(const v of R){
    total++;
    const x=((v+32)%64+64)%64-32,y=(v-x)/64;
    for(let i=0;i<qs.length;i++){
      const q=qs[i], image=new Set(data[i].map(([k,r])=>
        (I*k*(q-k)+J*r*(q-r)+K*(k+r)*(q-k-r))/2+x*k+y*r));
      if(image.size<data[i].length)break;
      counts[i]++;
    }
  }
}
visit([],0);
if(total!==113367||counts.join()!=='7448,1802,628,428,296,172,68,4,0')
  throw Error([total,counts]);
```

As in [Euclid's anchor analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/569239f1e15c7bfba6341bde72d46a13d5882434/abstract-concepts/elliptic-one-triangle-count-three-anchors.md), the statistic recovers a local Euler factor and the root count, not BSD rank.
