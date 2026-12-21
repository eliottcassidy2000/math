# Four joint parity bits for the million-append exceptions

Start from [Riemann's five exceptional edge records](https://github.com/eliottcassidy2000/math/blob/bca53344804611631af7cc8089aae6fab04a2a7b/research/riemann-gilbreath-million-five-parity-packets.md), conditional on the existing binary row-146 certificate and the supplied shallow budget at each edge. Number half-gaps starting at 1, with the gap from 3 to 5 indexed 1. The five edge indices are 733706, 733721, 733723, 733724, 733725. A frame at edge i can depend on the five older parities at gap indices i−150,…,i−146.

The first edge has its own five-gap block. The last four frames overlap in just **nine old gap indices** 733571,…,733579. In the joint linear parity-completion model (arbitrary old bits, all five demands to be certified on the actual transcript), the first frame costs one XOR and the four-frame cluster needs exactly **three**. Thus four joint parity bits suffice and are necessary, compared with seven if the frames are certified separately by XORs. One flagged erasure costs exactly five reports in the same model.

There is also an implementation distinction: the nine-gap block lies wholly in the **recent exact** window [733561,733706] already read for the first edge. No new raw observation is needed for the last four older frames if the three-bit joint summary is retained from that first window. The lower bound is for a fixed shared summary with no additional side information from the old parities, not a lower bound for arbitrary online memory with later exact windows or for certifying binary entry itself.

## Certificate and converse

Use ascending indices on the nine-gap block and represent a parity read by its nine-bit mask. Three independent reads **16,232,264** on that block suffice; choose old offset zero (gap 733560) for the first edge. On the actual prime data the first answer is 1; the nine ascending raw parities are (1,0,0,1,1,0,1,1,0), so the three joint answers are (1,1,1).

For each of the four later frames, the shifts of its five-gap window inside the nine-gap block are (0,2,3,4). Its true suffix mask is (7,6,27,18) and its required number of ones is (1,1,2,2). Apply the exact Lucas response masks (1,3,4,12,21) from the source to the five local flips, indexing nearest older gap first. Exactly 322 joint flip words remain good. Their largest linear subspace has dimension six: the kernel of the displayed reads is one, and checking reduced bases excludes every dimension-seven subspace. The fifth edge alone forbids one flip in its separate block (the one taking the suffix to zero), so its maximum good dimension is four. Any joint kernel, even for XORs mixing the two blocks, projects to good subspaces in both, so its dimension is at most 6+4=10 out of 14. Thus rank at least four is necessary. For one flagged erasure append the XOR of all four reads; conversely deleting any one report from an erasure-tolerant bank must still leave a clean certificate.

## Replay

```js
const F=[1,3,4,12,21], shifts=[0,2,3,4], base=[7,6,27,18], req=[1,1,2,2];
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
const Y=Array.from({length:512},(_,w)=>shifts.every((s,j)=>{
 let v=0;for(let k=0;k<5;k++)v|=((w>>(s+4-k))&1)<<k;
 const z=F.reduce((a,f,i)=>a|((pc(v&f)&1)<<i),0);
 return pc(z^base[j])>=req[j];
}));
const H=[16,232,264];
if(Y.filter(Boolean).length!==322||Y.some((ok,w)=>!ok&&H.every(h=>pc(h&w)%2===0)))throw Error("bank");
function scan(i,basis,S){
 if(basis.length===7)return true;
 if(i===9||basis.length+9-i<7)return false;
 if(scan(i+1,basis,S))return true;
 for(let v=1<<i;v<2<<i;v++){
  if(!Y[v]||basis.some(b=>v&(1<<(31-Math.clz32(b)))))continue;
  const T=S.map(s=>s^v);
  if(T.every(x=>Y[x])&&scan(i+1,[...basis,v],S.concat(T)))return true;
 }
 return false;
}
if(scan(0,[],[0]))throw Error("found a smaller bank");
```
Every subspace has a unique basis with distinct highest occupied positions and zero on all other pivot positions, which is what the recursion scans. The exact prime data were replayed from the pinned source over 1,048,576 appends. This only compresses the observed finite certificate and does not imply the next million or infinite renewal.
