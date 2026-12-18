# A 40-read one-lie Rule 30 bank and a 17-pair obstruction to periodic 36

**Proved.** On the 64-point dyadic offset grid for the folded pivot −41, keep j≡0,1,2,4,6 mod 8 and read offset 1024j. The resulting **40** fixed reads correct one wrong reply (distance exactly three). More generally, within banks built by keeping entire residue classes modulo 16 of that same grid, **40 is optimal**. Forty is an upper bound, not a universal optimum. It is a different construction from [Shannon's 41-read nonconsecutive bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) and does not use a local trade of that bank.

## Upper bound

The subgroup translation rotates the 64-bit difference mask, so normalize the smaller phase below 1024 as in [Euler's parent verifier](https://github.com/eliottcassidy2000/math/blob/78493dba2247507c25e622b06b67e5d657bdde5d/research/rule30-64-dyadic-bank-three-lies.md) and check eight residue rotations. If a parent difference mask occupies at least seven residue classes mod 8, any five kept residues contain at least four occupied classes, so the phase pair already has distance at least four. An exact replay checks the remaining 452,608 rotations. Its tight normalized comparison is (4,69363) at rotation seven, realized in the fixed bank by phases 7172 and 76531. The prefix of the checker below also supplies the arithmetic orbit model used for the lower bound.

~~~js
const result=(()=>{
const N=131072,step=1024,C=[0,1,2,4,6],W=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);let x=1n;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error("half period");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+step*j)&(N-1)])(j<32?lo:hi)[a]|=1<<(j&31);
function p(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const masks=Array.from({length:8},(_,t)=>C.reduce((v,j)=>v|(0x01010101<<((j+t)&7)),0));
let min=Infinity,witness=null,checked=0;
for(let a=0;a<step;a++)for(let b=a+1;b<N;b++){
 const L=lo[a]^lo[b],R=hi[a]^hi[b],u=L|R;
 if(p((u|u>>>8|u>>>16|u>>>24)&255)>=7)continue;
 for(let t=0;t<8;t++){const m=masks[t],d=p(L&m)+p(R&m);checked++;
  if(d<min){min=d;witness=[a,b,t];}if(d<3)throw Error("bad pair");
 }
}
if(min!==3)throw Error("distance");
return {min,witness,checked};
})();
if(result.checked!==452608||result.witness.join(",")!=="4,69363,7")throw Error("census");
~~~

## Lower bound within the mod-16 family

A 36-read bank keeps nine residue classes of the 64-grid mod 16. Rotate a putative kept set so that zero is included; there are C(15,8)=6435 cases. These **17 phase pairs** rule out all cases, without enumerating all phase pairs:
```
397,65934
653,66190
710,66247
28,65565
218,65755
87,65624
988,66525
256,65793
422,65959
645,66182
585,66122
382,65919
657,66194
722,26388
287,34811
99,14277
23,43950
```
For each pair, form its sixteen residue bucket counts. A candidate fails if a rotation of its kept set has sum below three. The pairs eliminate successive remaining candidates in counts
```
3636, 1215, 657, 396, 144, 108, 72, 63, 45, 27, 18, 9, 9, 9, 9, 9, 9.
```
The last three pairs have parent distances 18,19,19. Truncating the search to just the short-distance parent pairs leaves 27 unresolved banks, so the distant witnesses are what finish this particular certificate. Smaller mod-16 banks may be padded to 36, so they too are excluded.

~~~js
const N=131072,W=new Uint8Array(N);let x=1n;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
const pairs=[[397,65934],[653,66190],[710,66247],[28,65565],[218,65755],[87,65624],[988,66525],[256,65793],[422,65959],[645,66182],[585,66122],[382,65919],[657,66194],[722,26388],[287,34811],[99,14277],[23,43950]];
const expected=[3636,1215,657,396,144,108,72,63,45,27,18,9,9,9,9,9,9];
let P=[];
function f(A,j){if(A.length===9){P.push(A);return;}
 for(let i=j;i<=16-(9-A.length);i++)f([...A,i],i+1);
}
f([0],1);if(P.length!==6435)throw Error("kept sets");
for(let k=0;k<pairs.length;k++){
 const [a,b]=pairs[k],q=new Uint8Array(16),old=P.length;
 for(let j=0;j<64;j++)q[j&15]+=W[(a+1024*j)&(N-1)]^W[(b+1024*j)&(N-1)];
 P=P.filter(A=>Array.from({length:16},(_,t)=>t).every(t=>A.reduce((u,j)=>u+q[(j+t)&15],0)>=3));
 if(old-P.length!==expected[k])throw Error("certificate "+k);
}
if(P.length)throw Error("remaining");
~~~

The obstruction is a small *named* family of comparisons, not a sphere-volume argument. It complements the [48-read optimum for two lies in the same periodic family](rule30-mod16-puncture-exact-two-lie-family.md).
