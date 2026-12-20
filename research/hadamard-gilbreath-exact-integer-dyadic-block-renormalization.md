# Exact integer renormalization of dyadic constant blocks

[Euclid's aligned dyadic parity fence](https://github.com/eliottcassidy2000/math/blob/3770ed7dd75eef37b5508b4fb0dcb7ed1c6b0c81/research/euclid-gilbreath-aligned-dyadic-parity-block-fence.md) compresses depth by the block width. On a block-constant tape this is an **exact identity for ordinary absolute differences**. Write D for consecutive absolute differences and U_b for repetition of each entry b times. Then for any finite integer tape with at least two entries,
[
D^b U_b(a) = U_b(D(a))
]
for every power of two b, and no other width satisfies this for all tapes.

After fold one, seam j has amplitude H=|a[j+1]−a[j]| at index b(j+1)−1. Up to and including row b the supports of distinct seams are disjoint. A solitary seam therefore evolves only between 0 and H, so at row r its pulse is exactly H times Pascal row r−1 reduced modulo two, at indices b(j+1)−1−k, 0≤k<r. At row b, Pascal row b−1 is all ones exactly when b is a power of two. Those seam pulses then exactly tile the shorter tape. The unequal two-entry tape alone proves the converse.

Write d=qb+r, 0≤r<b. At r=0 the entire row is the replicated tape D^q(a). At r>0 the entire row encodes D^(q+1)(a) in disjoint Pascal pulses; the k=0 cell of each pulse recovers the corresponding exact magnitude. Thus equal full depth-d integer rows are equivalent to equal coarse integer rows at depth ceil(d/b), with no parity assumption on a.

## Sharp synthetic integer collisions

For N=262,144 and d=110, the parity minima at aligned widths 2,4,8,16,32 are attained by equal **integer** seed rows. Work on the coarse tape, start at constant value 1, and raise selected entries to 2. After one step this alphabet computes XOR exactly. Let c=ceil(110/b), P be the least power of two at least c, and repeat a single raised phase if c=P. Otherwise repeat two phases at distance Q, the least power of two at least P−c. In the coarse cyclic phase ring modulo z^P−1=(z+1)^P, (z+1)^c kills the word 1+z^Q. The raw mismatch counts are 8,192; 16,384; 32,768; 65,536; 65,536. They are sharp among parity-changing aligned-block masks, since the recurrence forces P-periodicity and excludes weight one per period when c<P. These positive synthetic half-gap tapes keep the normalized wall binary. No prime realization or compression of a general nonconstant prime tape is claimed.

The replay verifies 186,372 exact integer row identities, the width converse through 140, and all five explicit collisions.

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const U=(a,b)=>a.flatMap(x=>Array(b).fill(x));
const fold=(a,n)=>{for(let t=0;t<n;t++)a=D(a);return a;};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
function compressed(a,b,d){
 const q=Math.floor(d/b),r=d%b,y=fold(a,q);
 if(!r)return U(y,b);
 const out=Array(b*y.length-r).fill(0),z=D(y);
 for(let j=0;j<z.length;j++)for(let k=0;k<r;k++)if((k&(r-1))===k)out[b*(j+1)-1-k]=z[j];
 return out;
}
let checks=0;
for(let n=2;n<=6;n++)for(let m=0;m<3**n;m++){
 const a=Array.from({length:n},(_,i)=>Math.floor(m/3**i)%3);
 for(const b of [1,2,4,8,16]){
  let row=U(a,b);
  for(let d=0;row.length>0;d++){
   if(!eq(row,compressed(a,b,d)))throw Error(JSON.stringify({a,b,d}));
   checks++;row=D(row);
  }
 }
}
for(let b=1;b<=140;b++){const x=eq(fold(U([4,17],b),b),U([13],b));if(x!==((b&(b-1))===0))throw Error("non-dyadic test");}
const N=262144;
const results=[];
for(const b of [2,4,8,16,32]){
 const m=N/b,d=Math.ceil(110/b),P=2**Math.ceil(Math.log2(d)),a=Array(m).fill(1);
 const Q=P===d?0:2**Math.ceil(Math.log2(P-d));
 const z=a.map((x,i)=>x+(+(i%P===0||Q>0&&i%P===Q)));
 const A=U(a,b),Z=U(z,b);
 const flips=A.reduce((s,x,i)=>s+(x!==Z[i]),0);
 if(!eq(fold(A,110),fold(Z,110)))throw Error("collision");
 results.push([b,d,P,Q,flips]);
}
if(checks!==186372)throw Error("check count");
console.log(results);
```
