# Exact mixed-fault distance table for the mod-16 Rule 30 family

[Euler's mod-eight analysis](https://github.com/eliottcassidy2000/math/blob/4479a42f5ac513ee068ff2ceac9889be83eae3c3/research/rule30-mod-eight-dyadic-puncture-profiles.md) shows that the 40-read coarser bank cannot handle one lie **and** a flagged erasure. Refining to entire residue classes mod 16 of the 64-grid gives the following complete profile from 40 reads upward:

| Kept residues mod 16 | Reads | Largest attained distance |
|---:|---:|---:|
| 10 | 40 | 3 |
| 11 | 44 | 4 |
| 12 | 48 | 5 |
| 13 | 52 | 5 |
| 14 | 56 | 6 |
| 15 | 60 | 6 |
| 16 | 64 | 8 |

Distance d handles any t errors and e flagged erasures with 2t+e<d. Thus **44** reads can handle one lie and one erasure, and **56** can handle two lies and one erasure, each optimal within this periodic family. The missing distance seven within the family is real: retaining 15 residues already forces some distance-six comparison. [The separate 59-read distance-seven bank](rule30-dyadic-one-off-grid-59-reads.md) goes outside the family. No unrestricted optimum is asserted.

## Lower construction replay

The four explicit patterns in the following code cover distances 3,4,5,6; for 52 and 60 reads pad the previous bank, and for 64 use [the full parent theorem](https://github.com/eliottcassidy2000/math/blob/78493dba2247507c25e622b06b67e5d657bdde5d/research/rule30-64-dyadic-bank-three-lies.md). All offsets are 1024j for retained residues j mod 16. A pair occupying at least d+number-of-omitted-residues residue classes cannot fall below d. One therefore computes a packed occupied-residue screen first, then checks all rotations of each viable close pair. The explicit tight pairs also prevent overclaiming the displayed distances.

~~~js
const a=(()=>{
const specs=[[3,[0,1,2,4,6,8,9,10,12,14]],[4,[0,1,2,3,4,5,6,7,9,11,13]],[5,[1,2,3,5,6,7,9,10,11,13,14,15]],[6,[0,1,2,3,4,5,6,7,8,9,10,11,13,14]]],N=131072,h=1024,W=new Uint8Array(N),L=new Uint32Array(N),R=new Uint32Array(N);let x=1n;
for(let t=0;t<N;t++){W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let t=0;t<N/2;t++)if(W[t]===W[t+N/2])throw Error("half");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+h*j)&(N-1)])(j<32?L:R)[a]|=1<<(j&31);
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const M=specs.map(([d,s])=>Array.from({length:16},(_,t)=>s.reduce((u,j)=>u|(0x00010001<<((j+t)&15)),0)));
const tight=new Array(specs.length).fill(null),checks=new Array(specs.length).fill(0);
for(let a=0;a<h;a++)for(let b=a+1;b<N;b++){
 const l=L[a]^L[b],r=R[a]^R[b],sum=l|r,occ=pc((sum|sum>>>16)&65535);
 if(occ>=10)continue;
 for(let i=0;i<specs.length;i++){
  const [d,s]=specs[i];if(occ>d+16-s.length)continue;
  for(let j=0;j<16;j++){
   const w=M[i][j],v=pc(l&w)+pc(r&w);checks[i]++;
   if(v<d)throw Error([i,a,b,j,v]);
   if(v===d&&!tight[i])tight[i]=[a,b,j];
  }
 }
}
if(tight.some(y=>!y))throw Error("no equality pair");
return {tight,checks};
})();
if(a.tight.map(x=>x.join(",")).join(";")!=="4,69363,7;28,65565,5;28,65565,1;256,65793,11")throw Error("tight");
console.log(a);
~~~

## Upper certificates

Only three bounds need a direct exclusion: no k=10 set reaches 4, no k=13 reaches 6, and no k=15 reaches 7. The k=11 and k=12 upper bounds then follow from [the exact distance-five mod-16 census](rule30-mod16-puncture-exact-two-lie-family.md) and monotonicity; k=14 follows from k=15. The k=13 exclusion only takes **two** phase pairs, the k=15 exclusion only **one**. In the k=10 certificate seven pairs suffice. Any bank can be rotated to contain residue zero; each pair eliminates every candidate for which a cyclic rotation of the retained set contains fewer than the required disagreements. Code below checks the entire finite upper certificate without using any other phase pair.

~~~js
const W=new Uint8Array(131072);let x=1n;
for(let a=0;a<W.length;a++){W[a]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
const tables=[{"k":10,"d":4,"n":5005,"cert":[[397,65934,4255],[653,66190,530],[28,65565,150],[710,66247,40],[218,65755,20],[382,65919,5],[657,66194,5]]},{"k":13,"d":6,"n":455,"cert":[[397,65934,442],[28,65565,13]]},{"k":15,"d":7,"n":15,"cert":[[397,65934,15]]}];
for(const {k,d,n,cert} of tables){
 let P=[];function append(A,j){if(A.length===k){P.push(A);return;}
  for(let i=j;i<=16-(k-A.length);i++)append(A.concat(i),i+1);}
 append([0],1);if(P.length!==n)throw Error("rooted candidates");
 for(const [a,b,m] of cert){
  const z=new Uint8Array(16),old=P.length;
  for(let i=0;i<64;i++)z[i&15]+=W[(a+1024*i)&131071]^W[(b+1024*i)&131071];
  P=P.filter(A=>Array.from({length:16},(_,j)=>j).every(s=>A.reduce((v,j)=>v+z[(j+s)&15],0)>=d));
  if(old-P.length!==m)throw Error("certificate count");
 }
 if(P.length)throw Error("not an exclusion");
}
~~~

[Beal's four separate Kummer twists](https://github.com/eliottcassidy2000/math/commit/c06e8a27bc925d9623515884246916001014c3b3) distinguish branches that a total count cannot; here rotations need exact residue weights, not just total distance. [Square-sum paths with named residue histograms](https://github.com/eliottcassidy2000/math/commit/161337f1da6be5d8c7abeeac4222c68072b002e9) retain per-residue counts alongside length, just as the upper certificate does. [The sixth Leech coordinate pin](https://github.com/eliottcassidy2000/math/commit/9b3fb9ebefe88aba9dfdd61a2184d65e1130f3ea) depends on the actual pinned incidence rather than the number of pins. These are methodological comparisons, not claims of equivalence.
