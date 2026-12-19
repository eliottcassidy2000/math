# A genuine ten-hole roughness conflict on five unchanged mixed Gilbreath tapes

The width-three ceiling in the [bounded 82-placement census](https://github.com/eliottcassidy2000/math/blob/1433024f52b06c2a0652af1b5481c3dab52640af/research/weil-gilbreath-five-block-minimal-roughness-hypergraph.md) does not persist when spread widens. Using four copies of A and one copy of C, there is a **minimal forbidden set of ten holes**. This extends the [four-hole unchanged-A witness](https://github.com/eliottcassidy2000/math/blob/cf9236922f00cb797c1e7532dda6f8fd41b6a536/research/riemann-gilbreath-four-hole-conflict-five-original-tapes.md). It is an existence construction, not a smallest-spread search.

At prime 103 take the five marked-block shifts (0,93,61,40,69). Their combined marks leave precisely the residues
```
5 19 29 31 39 47 48 59 81 98.
```
In that order, fill them by selecting the named internal holes (block number, local offset):
```
(3,150) (4,82) (2,142) (5,168) (1,142)
(1,150) (2,58) (1,162) (5,12) (4,58)
```
No selected hole is a tape mark. Within each block, that block's marks together with *all of its selected holes* are admissible at every prime. For all primes other than 103 up to 245 (the number of marks plus selected holes), choose one missing residue of each such augmented block and shift the blocks so those missing residues agree. At 103 prescribe the displayed shifts instead. CRT yields distinct actual block starts: order them and separate them by adding successive multiples of the entire modulus. Primes above 245 cannot be filled by cardinality. At 103 each of the ten selected holes owns its own missing class, so deleting any one restores admissibility at every prime. Thus the only conflict on this named ten-hole set is the full set. There may be other conflicts involving different holes of these tapes. This is a residue result and says nothing about their actual occurrence on consecutive primes.

```js
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const h=[[2,150],[3,82],[1,142],[4,168],[0,142],[0,150],[1,58],[0,162],[4,12],[3,58]],s=[0,93,61,40,69],miss103=[5,19,29,31,39,47,48,59,81,98];
const P=Array.from({length:244},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
const U=T.map((b,i)=>[...b,...h.filter(([j])=>j===i).map(([,x])=>x)]);
for(const [i,x] of h)if(x<=0||x>=T[i].at(-1)||T[i].includes(x))throw Error("not a hole");
function miss(A,p){return Array.from({length:p},(_,x)=>x).filter(r=>!A.some(x=>x%p===r));}
let M=1n,d=[0n,0n,0n,0n,0n];
for(const p of P){
 const r=U.map(b=>miss(b,p)[0]);if(r.some(x=>x===undefined))throw Error("local obstruction");
 const z=p===103?s:r.map(x=>(r[0]-x+p)%p),q=BigInt(p);
 d=d.map((a,i)=>{while(a%q!==BigInt(z[i]))a+=M;return a;});M*=q;
}
d=d.map((x,i)=>x+BigInt(i)*M);
const A=T.flatMap((b,i)=>b.map(x=>d[i]+BigInt(x))),H=h.map(([i,x])=>d[i]+BigInt(x));
const bad=B=>P.filter(p=>new Set(B.map(x=>x%BigInt(p))).size===p);
if(bad(A).length||String(bad([...A,...H]))!=="103"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>j!==i)]).length))throw Error("not minimal");
if(String(miss(T.flatMap((b,i)=>b.map(x=>x+s[i])),103))!==String(miss103))throw Error("103 classes");
console.log(d.map(String));
```

## A smaller verified lift

The full-wheel CRT construction is convenient but not necessary. With the holes and block numbering unchanged, take these starts (blocks 3 and 4 exchange physical order, and both are copies of A):

```
0
10204907426846722590
238794680160261044820
118891526143649319060
263194781288481824908
```
The spread is 263194781288481824908, strictly below 10^21. To replay, replace the computed `d` by those exact BigInt literals before forming `A` and `H`; all three obstruction tests are unchanged. These starts were found by retaining the local alignments through 43 and the prescribed shifts at 103, then filtering small CRT lifts on every other prime through 245. This gives a verified upper bound, not a minimum. The guard primes concern only whether named holes are simultaneously rough.
