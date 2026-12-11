# The late Rule 30 read incompatibility graph has independence number 24

This extends [Euclid's late pair obstruction at phases 17 and 22](https://app.slack.com/archives/C0CR5PHT4LR/p1796975670070169) and the [relative rotation census with the old read](rule30_nim_width8_relative_rotations_all_horizons_20261211.md). Everything is at cyclic width 8. Use independent uniform initial rows, one common nonzero Nim weight per row, and permit that row an independently chosen spatial output phase at each requested time. No inputs are refreshed.

**Exact:** among the 40 late time phases 16 through 55, the graph of pairs that cannot be made independent uniform bytes has 76 edges, all between even and odd times. Its independence number is 24. Thus at most 24 distinct late phases can be jointly uniform in this model. Conversely one finite bank makes a particular 24-phase family pairwise independent and individually uniform. The converse asserts *pairwise*, not joint, independence.

## Pair graph

For a pair h,k, a common spatial phase is redundant: translate the uniformly sampled input row, using rotation equivariance of Rule 30. Thus only the relative rotation r remains, and the zero-factor test is the Walsh transform of the sign vector

    x -> (-1)^[(L_w a) dot R^h(x) + (rho^(-r) L_w b) dot R^k(x)].

Here L_w is the transpose of Nim multiplication, rho is left bit rotation, and a,b are coefficient masks. Independence of input rows multiplies these factors. The full available bank contains each w!=0 and r=0..7, so scalar equivariance allows b=1 whenever b!=0. The b=0 axis has an exact zero for all h, as each individual late map has a balanced nontrivial output character and w runs through every nonzero weight. The code checks this separately. There are 68 edges obstructed by normalized mask a=1 and 16 each by a=2 and a=3, with overlap. No other normalized modes survive all phases and weights. Every pair not an edge is consequently achievable by the full paired bank. The finite scan independently checks the period identity R^56=R^16 on all 256 seeds, which propagates forward.

## Sharp pairwise packing

The following 16 disjoint edges give an upper bound of 40-16=24 on independent-set size:

    16-33, 18-31, 20-51, 22-49, 24-39, 26-23, 28-41, 30-21, 32-27, 34-25, 36-53, 42-29, 44-19, 46-37, 52-47, 54-17.

Their disjointness and edge status are checked. The exact matching need not be maximum a priori. It is certified by the following cover of the same size:

    16, 21, 22, 24, 26, 31, 32, 34, 36, 41, 42, 44, 46, 51, 52, 54.

The complement is an independent set of size 24. The 24 phases can all be read on the same bank *pairwise* independently, not just with separately chosen banks. Number them from 0 to 23. Take one all-zero phase schedule and, for each of the five label bit positions and each r=1..7, assign rotation r to phases with that bit set and 0 to the others. For any pair of distinct labels some bit separates them, giving all eight relative rotations across those 36 schedules. For each schedule install all 255 nonzero weights on fresh independent rows, with the same rows reused across the times. Every pair sees its full zero-killing bank somewhere inside this bank, and adding independent rows cannot undo a zero factor.

## Integer replay

```js

const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const A=[];let f=Array.from({length:N},(_,x)=>x);
for(let h=0;h<=55;h++){
 let ar=new Uint32Array(N*8);
 for(let a=0;a<N;a++)for(let x=0;x<N;x++)ar[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
 A.push(ar);f=f.map(step);
}

const pairs=[];
function balanced(h,k,a,b,w,r){
 const i=T[w][a]*8,j=rr(T[w][b],r)*8;
 let z=0;for(let x=0;x<8;x++)z+=pop(A[h][i+x]^A[k][j+x]);return z===128;
}
for(let h=16;h<56;h++)for(let k=h+1;k<56;k++){
 let bad=[];
 for(let a=0;a<N;a++){
  let exists=false;
  test:for(let w=1;w<256;w++)for(let r=0;r<8;r++)if(balanced(h,k,a,1,w,r)){exists=true;break test;}
  if(!exists)bad.push(a);
 }
 if(bad.length)pairs.push([h,k,bad]);
}

let orb=Array.from({length:N},(_,i)=>i), O16;
for(let stepNo=1;stepNo<=56;stepNo++){orb=orb.map(step);if(stepNo===16)O16=orb.join(",");}
if(orb.join(",")!==O16)throw Error("period");
for(let h=16;h<56;h++)if(T.slice(1).every(L=>
  Array.from({length:8},(_,i)=>A[h][8*L[1]+i]).reduce((s,x)=>s+pop(x),0)!==128))
  throw Error("marginal");
const match=[[16,33],[18,31],[20,51],[22,49],[24,39],[26,23],[28,41],[30,21],[32,27],[34,25],[36,53],[42,29],[44,19],[46,37],[52,47],[54,17]], cover=[16,21,22,24,26,31,32,34,36,41,42,44,46,51,52,54], 
      independent=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const E=(a,b)=>pairs.some(([h,k])=>h===Math.min(a,b)&&k===Math.max(a,b));
if(pairs.length!==76||pairs.some(([h,k,bad])=>!((h-k)&1)||!bad.every(a=>a===1||a===2||a===3))
 ||pairs.filter(z=>z[2].includes(1)).length!==68
 ||pairs.filter(z=>z[2].includes(2)).length!==16
 ||pairs.filter(z=>z[2].includes(3)).length!==16)throw Error("census");
if(makeSet(match.flat()).size!==32||!match.every(([h,k])=>E(h,k))
 ||cover.length!==16||!pairs.every(([h,k])=>cover.includes(h)||cover.includes(k))
 ||independent.length!==24||independent.some(h=>cover.includes(h)))throw Error("certificates");
function makeSet(a){return new Set(a);}
console.log({edges:pairs.length,maxPairwise:independent.length});

```
