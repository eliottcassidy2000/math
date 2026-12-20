# From the prime cross-block square to a cube, and the exact paired-lane trusted budget

**Finite prime witness and exact model.** [Cauchy's square](https://github.com/eliottcassidy2000/math/blob/a18f269aed2370c2592c395729059504efaee302/research/cauchy-gilbreath-prime-cross-block-two-lie-square.md) extends to a complete three-dimensional cube in one rank/residue fiber. Thus **three** adaptive trusted XORs are sharp for three raw errors in that actual-prime fiber, with all physical sites available once.

Use sixteen lanes at lag thirty-two and require each opposite pair {j,j+8} to have even parity. Count the odd-prime rank from 3 as index zero. In phase 14 and start-prime residue 15 mod 16, the eight masks supported on the named logical pairs 1,3,5 all occur. In the table m is the logical mask and the physical mask is 257m. Each interval contains precisely 48 consecutive odd primes.

|m|first prime|terminal prime|
|--:|--:|--:|
|0|39660767|39661571|
|2|44345839|44346719|
|8|36121279|36121979|
|10|11724847|11725639|
|32|9540127|9540911|
|34|21816623|21817441|
|40|11388463|11389289|
|42|35599183|35599937|

This is the first closing cube in terminal-prime order in an odd-only sieve through 10^8. Direct trial division independently verified each listed interval and its mask. For the lower bound give a single physical 1 in each of the three named pairs and zeros elsewhere. The transcript is three raw errors away from every vertex of the cube. On the zero trusted-answer path fewer than three linear forms cannot eliminate all nonzero points in the three-dimensional cube subspace. An interleaved query strategy cannot separate a survivor that agrees on all queries along that path.

## All-error formula on the complete paired support

For b logical pairs and t wrong raw answers, allow at most one read per physical site, up to the full 2b budget. Put K(s,d) for the largest dimension of a binary linear length-s code with every nonzero word of weight at least d. Then the optimal numbers of trusted XORs are

    adaptive: max_{0≤e≤min(b,t)} [ b − K(b−e, floor((t−e)/2)+1) ]
    fixed:    b − K(b,t+1).

A physical transcript has e discordant pairs and b−e unanimous pairs. Distances from a genuine candidate are exactly e+2 times the Hamming distance between its unanimous restriction and the unanimous reported word. If zero is possible, that reported word has weight at most h=floor((t−e)/2). On the b−e unanimous coordinates, take a distance-(h+1) linear code, puncture its reported 1s, reinsert zeros there, and set all discordant-pair coordinates to zero in the candidate kernel. Its dimension is unchanged and every nonzero candidate in it is too far from the unanimous reported word. Checking membership using the codimension many forms proves the upper bound. This is the [single-even-bank puncturing idea](https://github.com/eliottcassidy2000/math/blob/76cd7e11686a96fb5ec60210a94728814d101b79/research/shannon-balanced-lanes-all-noise-trusted-puncturing.md) on the surviving unanimous coordinates.

For the lower bound pick e discordant pairs and all other reported pairs 00. The common trusted-answer kernel projects injectively onto unanimous pairs with minimum nonzero weight h+1: any counterexample there yields a candidate within t raw errors of the chosen complete transcript. This remains true with interleaving or skipped reads. For fixed pools the raw radius-t balls for zero and a nonzero kernel word intersect iff their physical separation is ≤2t, i.e., iff logical weight ≤t.

For three lies at b=8, the adaptive formula equals three: e=3 forces it, and e=0,1,2 give at most two using the ordinary even code when the distance is two. Thus the real-prime cube proves sharpness without claiming saturation of the whole paired support. For every b≥4, the adaptive four-lie formula simplifies to max(4,ceil(log₂(b+1))); the two competing witnesses are the all-zero coding constraint and the four-dimensional discordant cube. Neither formula is an integer cooling claim.

## Sieve replay

~~~js
const hit=(()=>{
const B=100_000_000,A=new Uint8Array((B>>1)+1),R=new Uint32Array(64),first=new Uint32Array(128*256),end=new Uint32Array(128*256); 
for(let p=3;p*p<=B;p+=2)if(!A[p>>1])for(let x=p*p;x<=B;x+=2*p)A[x>>1]=1;
let k=0,w=0,win=null;
const triples=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let l=j+1;l<8;l++)triples.push((1<<i)|(1<<j)|(1<<l));
main:for(let p=3;p<=B;p+=2)if(!A[p>>1]){
 R[k&63]=p;if(k>=32)w=(w>>1)|(((p^R[(k-32)&63])&2)<<14);
 if(k>=47&&(w&255)===(w>>8)){
  const start=R[(k-47)&63], key=8*((k-47)&15)+((start&15)>>1),u=w&255,D=key*256;
  if(!end[D+u]){
   first[D+u]=start;end[D+u]=p;
   for(const v of triples)if((u&v)===u){
    let rows=[],m=v;while(true){if(!end[D+m])break;rows.push([m,first[D+m],end[D+m]]);if(!m){win={key,phase:key>>3,residue:2*(key&7)+1,v,rows};break main;}m=(m-1)&v;}
   }
  }
 }
 k++;
}
return win;
})();
if(!hit||[hit.phase,hit.residue,hit.v].join()!=="14,15,42")throw Error(JSON.stringify(hit));
console.log(hit);
~~~
