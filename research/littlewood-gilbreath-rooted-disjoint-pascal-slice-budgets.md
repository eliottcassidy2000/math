# Several Pascal slices give disjoint late-driver budgets on the prime-2 wall

The actual prime prefix through **110,389,991** certifies the following on every later right edge, including that endpoint and arbitrary integer completions:

| Inclusive driver depth | Guaranteed odd drivers at that depth or later |
|---:|---:|
| 0 | 32,235 |
| 1,048,576 | 24,095 |
| 2,097,152 | 15,920 |
| 3,145,728 | 7,939 |

In particular, below depth 1,048,576 no driver of height ≤24,096 can dominate its suffix in the [exact gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md). The deeper and taller cases, and control of the actual next gap, are still open.

The new feature is **additivity**. Different high-digit choices force drivers in disjoint residue classes. Lower bounds from the [single-shift very deep certificate](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md) or from the [two-slice one-bit fence](https://github.com/eliottcassidy2000/math/blob/2a426f3eb6854853630a30e01fa94a213e1358d0/research/littlewood-gilbreath-prime2-four-million-depth-lower-gate-fence.md) should not simply be summed into this number: they may locate the same drivers.

## Exact projection onto a pattern of high bits

Let M,J be powers of two. For the aligned block of reversed half-gap parities starting at qM, its low-digit transform at u equals the XOR of right-driver parities at indices vM+u, v contained in q as a binary mask. Let B=2^k. If the k bits of q at J,2J,…,BJ/2 are all zero, then q+rJ, 0≤r<B, sets exactly those bits according to r and changes no other bits. Take the second subset transform over the row index r.

For high mask w, the second transform at (w,u) is the XOR of drivers vM+u with *exactly* that high-bit pattern, and the other high bits of v contained in q. To prove this, a fixed candidate v with chosen high pattern z appears once per r with z contained in r contained in w. That count is odd precisely when z=w. A nonzero transformed entry therefore forces a driver of depth at least wJM+u. Distinct pairs (w,u) certify disjoint sets of drivers. In particular, summing the weights for w≥a gives a guarantee beyond depth aJM.

We need not know q in advance. Take 2B−1 aligned blocks spaced JM apart. Among the first B high addresses q,q+J,…,q+(B−1)J exactly one has the k selected bits zero. Starting there, there are B blocks available, which give the exact cube above. All alignment and start choices can be addressed with a fixed reversed prefix of length (2B−2)JM+2M−1. This uses no claim about future gaps, and works for any k.

## Actual prefix and replay

Use k=2, M=16384, JM=1048576. The sieve uses the first 6,324,223 actual half-gaps from 3. For each of the four starting strips, and all possible low alignments, the replay counts all four disjoint pattern weights. It minimizes the *sum* of the relevant weights for the same alignment, rather than adding unrelated minima. The final four entries are the certified depth budgets above.

```js
const run=(M,D,X)=>{
const B=4,N=(2*B-2)*D+2*M-1,S=new Uint8Array((X>>>4)+1);
const mark=x=> (S[x>>>4]>>>((x>>>1)&7))&1;
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let j=p*p;j<=X;j+=2*p)S[j>>>4]|=1<<((j>>>1)&7);
const bits=Array.from({length:2*B-1},()=>new Uint8Array(2*M-1));let k=0,last=3;
for(let p=5;p<=X&&k<N;p+=2)if(!mark(p)){
 const a=Math.floor(k/D),r=k-a*D;if(r<2*M-1)bits[2*B-2-a][2*M-2-r]=((p-last)/2)&1;
 last=p;k++;}
if(k!==N)throw Error("raise X");
const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
function zeta(A){for(let s=1;s<A.length;s*=2)for(let j=0;j<A.length;j++)if(j&s)A[j]^=A[j^s];return A;}
const W=bits.map(g=>{const A=zeta(g.slice(0,M)),F=new Uint32Array(M/32);A.forEach((a,i)=>F[i>>>5]|=a<<(i&31));return F;});
const mn=Array.from({length:4},()=>Array.from({length:4},()=>[Infinity,-1]));
let Q=M/32;
for(let s=0;s<M;s++){
 for(let i=0;i<4;i++){
   const C=W[i],E=W[i+1],F=W[i+2],G=W[i+3];let a=0,b=0,c=0,d=0;
   for(let t=0;t<Q;t++){const x=C[t],y=E[t],z=F[t],w=G[t];a+=pc(x);b+=pc(x^y);c+=pc(x^z);d+=pc(x^y^z^w);}
   const g=[a+b+c+d,b+c+d,c+d,d];
   for(let w=0;w<4;w++)if(g[w]<mn[i][w][0])mn[i][w]=[g[w],s];
 }
 if(s%4093===0||s===M-1)for(let i=0;i<W.length;i++){let A=zeta(bits[i].slice(s,s+M));for(let j=0;j<M;j++)if(A[j]!==((W[i][j>>>5]>>>(j&31))&1))throw Error("audit");}
 if(s===M-1)break;
 for(let i=0;i<W.length;i++){
 const C=W[i],g=bits[i], hi=((C[Q-1]>>>31)^g[s]^g[s+M])&1;
 for(let j=0;j<Q-1;j++)C[j]^=(C[j]>>>1)|(C[j+1]<<31);
 C[Q-1]=(C[Q-1]^(C[Q-1]>>>1))&0x7fffffff | hi<<31;
 }
}
return {M,D,N,last,mn,guaranteed:mn[0].map((_,i)=>Math.min(...mn.map(m=>m[i][0])))};
};
if(JSON.stringify(run(16384,1048576,125000000))!=="{\"M\":16384,\"D\":1048576,\"N\":6324223,\"last\":110389991,\"mn\":[[[32235,10258],[24095,5954],[15920,5954],[7948,5954]],[[32321,14034],[24126,10851],[16023,5687],[7939,2220]],[[32251,9718],[24182,8464],[16051,11628],[7952,14309]],[[32238,11189],[24161,11932],[16023,8600],[7955,8600]]],\"guaranteed\":[32235,24095,15920,7939]}")throw Error("replay");
```
