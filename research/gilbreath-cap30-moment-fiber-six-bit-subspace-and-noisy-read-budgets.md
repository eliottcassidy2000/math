# The cap-30 moment fibers have an exact six-dimensional linear coding core

This is the same [14-swap cap-30 wall-and-seam fiber](https://github.com/eliottcassidy2000/math/blob/72961010d0055cf52469acb25fa738f4bbec7f66/research/littlewood-gilbreath-wheel128-exact-wall-alias-and-third-moment.md) and the same side information as [Lagrange's cubic modulus census](https://github.com/eliottcassidy2000/math/blob/7a4e5881d07d3867c32c85978ea86d6e61e8ccab/research/gilbreath-wheel128-sharp-cubic-moment-moduli.md): the first two raw gap moments are already known **exactly and without error**. Only the following extra reads are priced. On this fiber they already determine the number c of chosen swaps and their address sum s.

| Additional read model | Clean | Correct one wrong extra reply |
|---|---:|---:|
| Fixed physical gap taps, no physical reread | 6 | 11 |
| Adaptive physical gap taps, no physical reread | 5 | **9** (see addendum) |
| Fixed parity replies | 6 | 10 |

Fixed parity here means the same bank in all side-information fibers. A parity may read one site from each selected swap pair; the opposite site's bit differs by a known constant. Physical taps may read both distinct sites of a swap, but may not reread a site. Unchanged positions are constant and never help. Feedback in the clean row uses the already-known fiber.

## A compressed code that is also forced

Index the 14 free bits by the addresses
```
15,29,34,47,49,64,66,84,91,96,101,110,117,122.
```
Let D contain the nonzero XOR differences of any two assignments with equal (c,s), across all fibers. A fixed linear parity bank corrects t wrong replies and e flagged missing replies iff every difference in D has image of Hamming weight at least 2t+e+1. This statement does not require any particular fiber to contain a subspace.

The exact finite calculation gives |D|=872 and the key two certificates:
- Projection to the six swap addresses **29,47,49,64,91,96** is nonzero on every d in D. Equivalently the six named raw bits are already sufficient, and the other eight are not needed for a clean fixed bank.
- In little-endian masks the vectors **1232, 2309, 15827, 178, 13467, 726** span a six-dimensional subspace U whose 63 nonzero elements are all in D. Thus each of these directions is a real collision somewhere, though not all in one moment fiber. The largest single fiber has only 30 candidates.

Consequently the optimum number of fixed parity replies for *any* combination of t lies and e erasures is exactly the minimum length of a binary linear code of dimension six and minimum distance 2t+e+1. Restrict the bank to U for necessity. For sufficiency encode the six raw bits by any such linear code. In particular clean reads need six; one flagged erasure needs seven (add overall parity); one lie or two erasures need ten, since nine outputs for 64 codewords cannot satisfy 64·(9+1)≤512 in the one-lie case. For two erasures the minimum-distance requirement is the same. At length ten take the kernel of the four-row parity-check matrix whose columns are the nonzero masks 1,…,10. It has dimension six and distance three. This is why a dimension bound based only on the largest fiber underprices a single universal linear bank.

## Physical reads and the exact feedback saving

A fixed physical bank without rereads is a choice of multiplicities h_i∈{0,1,2}, one or both disjoint positions of swap i. Correction of one error is equivalent to Σ_(i in supp d) h_i≥3 for all d in D. Checking only the 136 inclusion-minimal supports suffices (19 have size four, 103 size six, and 14 size eight). Eleven reads work by omitting addresses 15,49,122 and taking one site of each remaining swap. To rule out ten, start with the zero bank, branch on putting one additional copy on an unsatisfied support, and prune when even placing the entire support's deficit exceeds the budget. The memoized search has exactly 11,138 states. It permits both physical sites of every swap; it does not claim that 10 fails only because rereads were disallowed.

Under clean feedback, if the current fiber is S then the exact worst number satisfies one plus the minimum, over nontrivial raw coordinate splits, of the larger of the two child costs. Both children must be decoded; a singleton costs zero. Enumerating all 2,650 fibers evaluates this exact recursion. The worst is five, already necessary because of the 30-element fiber. There are 214 fibers attaining five adaptive reads. Even choosing the fixed physical bank *after* learning (c,s) has worst cost six: 90 fibers require it, including (6,363), which has only 17 assignments. The replay checks the whole cost distribution.

The cubic moment can thus be replaced by a small named physical bank or by pooled parity, with distinct prices for honest, noisy and adaptive reports. This is an exact finite synthetic collar result. It does not show that a wheel-certified collar is a real consecutive-prime run or that a moment read resolves the prime-2 wall.

## Replay

```js
const J=[15,29,34,47,49,64,66,84,91,96,101,110,117,122],N=1<<J.length, F=new Map(),D=new Uint8Array(N),W=new Uint8Array(N),S=new Uint16Array(N);
for(let m=0;m<N;m++){if(m){const h=m&-m,j=31-Math.clz32(h);W[m]=1+W[m^h];S[m]=J[j]+S[m^h];}const k=W[m]+':'+S[m],f=F.get(k)??[];for(const a of f)D[m^a]=1;f.push(m);F.set(k,f);}
const C=[1232,2309,15827,178,13467,726].reduce((A,x)=>A.concat(A.map(y=>x^y)),[0]);
if(new Set(C).size!==64||C.slice(1).some(x=>!D[x])||D.reduce((a,b)=>a+b)!==872)throw Error('cube');
const raw=826;
if(W[raw]!==6||[...D.keys()].some(x=>D[x]&&!(x&raw)))throw Error('clean bank');
const U=D.slice();
for(let b=0;b<14;b++)for(let m=0;m<N;m++)if(m>>b&1) U[m]|=U[m^(1<<b)];
if([...U.keys()].filter(m=>W[m]===8&&!U[m]).length!==67)throw Error('count');
const ham=[];
for(let m=0;m<1024;m++){
 let z=0;for(let j=0;j<10;j++)if(m>>j&1)z^=j+1;
 if(!z)ham.push(m);
}
if(ham.length!==64||ham.slice(1).some(m=>W[m]<3))throw Error('code');
const L=[...D.keys()].filter(m=>D[m]).sort((a,b)=>W[a]-W[b]),minimal=[];
for(const m of L)if(!minimal.some(n=>(n&m)===n))minimal.push(m);
const noRead=(1<<0)|(1<<4)|(1<<13);
if(minimal.length!==136||minimal.some(m=>W[m&~noRead]<3))throw Error('11-bank');
const V=minimal.map(m=>J.map((_,i)=>i).filter(i=>m>>i&1));
const pow=J.map((_,i)=>3**i),h=new Uint8Array(14),S0=new Set();
function can(cost,code){
 if(S0.has(code))return false;S0.add(code);
 let best=null,p=-1;
 for(const a of V){let s=0,c=[];for(const i of a){s+=h[i];if(h[i]<2)c.push(i);}
  if(s>=3)continue;if(cost+3-s>10)return false;
  if(!best||c.length<best.length||c.length===best.length&&3-s>p){best=c;p=3-s;}
 }
 if(!best)return true;
 for(const i of best){h[i]++;if(can(cost+1,code+pow[i]))return true;h[i]--;}return false;
}
if(can(0,0)||S0.size!==11138)throw Error('physical lower bound');
const histFix={},histAd={},witnessFix={},witnessAd={};let calls=0;
function result(a){
 const diff=new Set();for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)diff.add(a[i]^a[j]);
 const ds=[...diff];
 let f=-1,Q=0;
 for(let d=0;d<=14&&f<0;d++)for(let m=0;m<N;m++)if(W[m]===d&&ds.every(x=>x&m)){f=d;Q=m;break;}
 const M=a.map((_,i)=>2**i), full=2**a.length-1, high=J.map((_,b)=>a.reduce((s,x,i)=>s+((x>>b&1)?M[i]:0),0));
 const mem=new Map();
 function opt(S){
   if((S&(S-1))===0)return 0;
   if(mem.has(S))return mem.get(S);
   let z=99;for(const h of high){const B=(S&h)>>>0;if(!B||B===S)continue;z=Math.min(z,1+Math.max(opt(B),opt((S^B)>>>0)));}
   mem.set(S,z);return z;
 }
 const g=opt(full);calls+=mem.size;return [f,g,Q];
}
for(const [k,a] of F){const [b,d,Q]=result(a);histFix[b]=(histFix[b]||0)+1;histAd[d]=(histAd[d]||0)+1;witnessFix[b]??=[k,a.length,Q];witnessAd[d]??=[k,a.length,Q];}
if(Object.values(histFix).join()!=="640,320,416,428,374,382,90"||Object.values(histAd).join()!=="640,320,468,496,512,214"||calls!==496632)throw Error([histFix,histAd,calls]);
```

## Addendum: adaptive raw one-lie optimum is nine, without a physical reread

The 30-candidate fiber forces at least nine reads: for each candidate a depth-eight adaptive protocol can produce the honest transcript and eight distinct single-lie transcripts (pad shorter branches for the count). Thus it would need at least 30·9>2⁸ leaves. The exact weighted branching search below attains nine on **every** fiber using at most the two different physical positions of each swap. In particular fixed parity with one lie costs ten, while *adaptive physical* reads cost nine. This does not claim fixed and adaptive pooled parity agree.

The state keeps two disjoint candidate sets (lie still available, lie spent), plus the number of sites already read for each swap. For a prospective answer, move inconsistent honest-layer candidates to the spent layer, and discard inconsistent spent-layer candidates. With r remaining reads, a state needs at least (r+1)|honest|+|spent| leaves; the search prunes above 2^r. Each possible raw query is tried unless one branch is empty, in which case skipping it dominates. The minimax algorithm supplies a tree, not simply a distance bound. The replay visits 86,716 nontrivial states across the 2,650 fibers with the specified search order.

Append to the preceding replay:

```js
function adaptive(a,t){
 const H=J.map((_,i)=>a.reduce((s,x,j)=>s+((x>>i&1)*2**j),0)>>>0), pm=J.map((_,i)=>3**i), memo=new Map();
 const pc=x=>{let n=0;for(;x;x=(x&(x-1))>>>0)n++;return n;};
 let states=0;
 function go(A,B,r,u){
  const x=(A|B)>>>0;if(!(x&(x-1)))return true;
  if(!r||pc(A)*(r+1)+pc(B)>2**r)return false;
  const k=A+','+B+','+r+','+u,old=memo.get(k);if(old!==undefined)return old;
  states++;let children=[];
  for(let i=0;i<14;i++)if(Math.floor(u/pm[i])%3<2){
   const h=H[i],A1=(A&h)>>>0,A0=(A^A1)>>>0,B1=((B&h)|A0)>>>0,B0=((B&~h)|A1)>>>0;
   if(!A0&&!B0||!A1&&!B1)continue;
   const z0=pc(A0)*r+pc(B0),z1=pc(A1)*r+pc(B1);
   if(z0<=2**(r-1)&&z1<=2**(r-1))children.push([Math.max(z0,z1),i,A0,B0,A1,B1,z0>=z1]);
  }
  children.sort((a,b)=>a[0]-b[0]);
  for(const [_,i,A0,B0,A1,B1,first] of children){
   const U=u+pm[i];if((first?go(A0,B0,r-1,U)&&go(A1,B1,r-1,U):go(A1,B1,r-1,U)&&go(A0,B0,r-1,U))){memo.set(k,true);return true;}
  }
  memo.set(k,false);return false;
 }
 return [go(2**a.length-1,0,t,0),states];
}
let total=0,bad=[],mx=0,maxkey="";
for(const [k,a] of [...F].sort((x,y)=>y[1].length-x[1].length)){
 const [ok,n]=adaptive(a,9);total+=n;if(n>mx){mx=n;maxkey=k;}if(!ok)bad.push(k);if(bad.length===5)break;
}
if(bad.length||total!==86716||mx!==237)throw Error([bad,total,mx,maxkey]);
```
