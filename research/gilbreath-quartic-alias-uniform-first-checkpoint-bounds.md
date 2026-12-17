# Quartic alias settings: sharp waiting times, not just existence

For the palette in [the four-conflict analysis](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md), set (s=b+j^4+3j). Fix an allowed set E of requested offsets, and duplicate every other owner (one or more different mod-13 digits). This makes the setting maximal for that E. A hit means all the marked offsets are covered at the same j by the wheel {3,5,7,11,13}. Then the smallest uniform number of consecutive j's guaranteed to contain a hit has this distribution over the 81 settings:

| Requests | 1155 | 7007 | 10010 | 12012 | 15015 |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 0 |
| 1 | 0 | 2 | 2 | 2 | 2 |
| 2 | 0 | 0 | 4 | 8 | 12 |
| 3 | 0 | 0 | 0 | 8 | 24 |
| 4 | 0 | 0 | 0 | 0 | 16 |

The best single requests are 62 and -28 (7007). The best pair is 10010, obtained by (62,68), (68,-28), (62,-22), or (-28,-22). All four-request settings need the full 15015. A one-request example already needs a full period: with E={66} and b=58 there is exactly one hit, at j=14592 mod 15015. In contrast with the all-intercept existence certificate, timing retains the actual j labels: at b+2145 the same example has its only hit at 3867. E={62}, b=62 has four hits at 578, 7585, 10588, 12590; its largest gap between hits is 7007. E={62,68}, b=56 has exactly 4582 and 9587, whose larger cyclic gap is 10010. With no requests all hits repeat mod 1155; b=13 has the single hit 1152 modulo 1155.

**Run interpretation.** A consecutive interval in j on which *every marked integer exceeds 13 and is prime* cannot have length at least the indicated bound: a hit actually makes every marked value composite. This is sharp for absence of simultaneous wheel hits, not for all-prime intervals. Many indices before a hit can already contain at least one composite. For the original Gilbreath array an additional theorem is needed to put a real bad wall in such a locked quartic family. No such reduction is asserted.

**Proof of enumeration.** The anchor-image/loss analogy from [the frieze atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4b5a82594defe853bf3e18e600e403f99c868308/abstract-concepts/frieze-port-anchor-image-and-isotropic-kernel.md) suggests keeping the mark and its entire fiber instead of just asking whether it has a witness. For exactness, a duplicated owner is covered iff it is covered by a base prime: if not, the marked offsets have at least two different mod-13 residues and 13 cannot cover both. At a given shift keep A (base-covered owners) and B (wheel-covered new offsets); thus the exact shifts have A containing the complementary owner mask and B containing E. For each admissible shift and each j mod W, there is exactly one b solving s=b+f(j) mod W. Accumulate the successive hit gaps in j order (including the wraparound) for that b. The longest cyclic gap g is the exact least window length: there are g−1 misses between its endpoints. The preimage loop below avoids searching a fresh polynomial root problem for each b. Uses BigInt for fourth powers.

```js
const result=(()=>{
const {W,masks,Sfull,f}=(()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015;
const f=Array.from({length:W},(_,j)=>Number((BigInt(j)**4n+3n*BigInt(j))%BigInt(W)));
const S=[];for(let s=0;s<W;s++){let a=0,b=0;if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;D.forEach((d,i)=>{if(P.slice(0,4).some(p=>(s+d)%p===0))a|=1<<i});N.forEach((d,i)=>{if(P.some(p=>(s+d)%p===0))b|=1<<i});S.push([s,a,b])}
const masks=[];for(let e=0;e<256;e++)if(!((e>>4)&e)) masks.push(e);
return {S:S.length,counts:masks.map(e=>S.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).length), f,Sfull:S,W,masks};
})();
const out=[];
for(const e of masks){
 const S=Sfull.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]);
 const first=new Int32Array(W).fill(-1),last=new Int32Array(W),hits=new Uint16Array(W),big=new Int32Array(W),at=new Int32Array(W);
 for(let j=0;j<W;j++)for(const s of S){let b=s-f[j];if(b<0)b+=W;
  if(first[b]<0)first[b]=j;else if(j-last[b]>big[b]){big[b]=j-last[b];at[b]=last[b];}
  last[b]=j;hits[b]++;
 }
 let max=0,b0=-1,hmin=W;const hist={};for(let b=0;b<W;b++){
  if(!hits[b])throw Error('missing');
  const g=first[b]+W-last[b];if(g>big[b]){big[b]=g;at[b]=last[b]}
  if(max<big[b]){max=big[b];b0=b} hmin=Math.min(hmin,hits[b]);hist[big[b]]=(hist[big[b]]||0)+1;
 }
 out.push({e,count:S.length,max,b0,start:at[b0],hits:hits[b0],hmin,hist});
}
return out
})();
const groups=Array.from({length:5},()=>({}));
for(const a of result){
 const k=a.e.toString(2).replaceAll("0","").length;
 groups[k][a.max]=(groups[k][a.max]||0)+1;
 if(a.count!==104-22*k)throw Error("shift census");
}
const expected=[{1155:1},{7007:2,10010:2,12012:2,15015:2},
 {10010:4,12012:8,15015:12},{12012:8,15015:24},{15015:16}];
if(JSON.stringify(groups)!==JSON.stringify(expected))throw Error("gap census");
console.log(groups);
```
