# The fifth grid with one erasure: sharp margin 38/512, exactly fifty times

Work on the same six normalized seeds as the [fifth-grid clearance](https://github.com/eliottcassidy2000/math/blob/ec84e82d7d1259bf6e69d25d0e522a63802211f3/research/lonely-runner-fifth-grid-normalized-probe-banks-five-and-seven.md), with the same sign-reduced odd time pairs. Now require a witness even if any one entire time pair is unavailable. The strongest guaranteed separation is **38/512**. The minimum fixed normalized bank attaining that guarantee is **50 times**. The occurrence of 50 in the [no-erasure 41/512 problem](https://github.com/eliottcassidy2000/math/blob/a48fb4090aef77b0d9f471720207d09e8bfdcc96/research/lonely-runner-fifth-grid-sharp-margin-fifty-named-times.md) is a separate optimization, not an identity of the two witness families.

## Forced probes and exact residual budget

At separation numerator 38, the 196608 coherent lifts give 185192 distinct masks, none with fewer than two witnesses. There are 24 forced times, each appearing in a two-witness mask (both must be taken). Remove these times from the constraints while decrementing each row's demand by the number it already got; discard satisfied and dominated constraints. This leaves 1666 residual constraints of demand one or two. Branching on all subsets of size equal to a chosen row's deficit rules out 25 further times. A 26-time completion works.

    forced:     3 25 39 41 53 59 69 75 87 89 103 125 131 153 167 169 181 187 197 203 215 217 231 253
    completion: 1 11 27 29 45 47 55 73 81 83 99 101 117 127 129 139 157 173 175 183 201 209 211 227 245 255

Every entry is divided by 512. A sharp lift is

    1 11 113 27 100 29 84 46 333 332 73 57 264 296 24.

Its highest separation scores are 47 at numerator 69, 38 at numerators 101 and 155, and 36 at 241. Erasing 69 excludes 39/512 even on the entire grid. Conversely the certified 50-time bank always has two witnesses at 38/512. A fixed absolute-time bank covering all unnormalized speed tuples requires all 128 sign pairs even at the sharp erasure margin: take any two-witness mask from the census and dilate the common speed residue. For each chosen residue there is a dilation sending one of those two witnesses onto it, so every residue is mandatory. In the actual model an erasure refers to a sign pair; counting the positive and negative representative twice would be a different model.

## Standalone integer replay

```js
const A=Array.from({length:128},(_,i)=>2*i+1), base=[1,11,15,27,28,29,44,46,51,52,55,57];
const circ=(x,m)=>{let a=x%m;return Math.min(a,m-a)};
const bit=a=>1n<<BigInt((a-1)/2);
const cnt=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const M=Array.from({length:512},(_,v)=>A.reduce((b,a)=>circ(v*a,512)>=38?b|bit(a):b,0n));
const S=[];
for(let b=0;b<4096;b++){
 const v=base.map((x,i)=>x+128*(b>>i&1)), C=new Set();
 for(let a=1;a<128;a+=2)if(v.every(x=>circ(x*a,256)>=16))C.add(circ(a,32));
 if(C.size===3)S.push([...v,...[...C].map(x=>8*A.find(y=>x*y%32===1))].map(x=>circ(x,256)));
}
const pool=new Set();
for(const v of S)for(let b=0;b<32768;b++){
 let m=(1n<<128n)-1n;
 for(let i=0;i<15;i++)m&=M[v[i]+256*(b>>i&1)];
 pool.add(m);
}
if(S.length!==6||pool.size!==185192)throw Error('lifts');
let F=0n;
for(const m of pool){const c=cnt(m);if(c<2)throw Error('margin');if(c===2)F|=m;}
if(cnt(F)!==24)throw Error('forced');
const R=[null,new Set(),new Set()], E=[];
for(const m of pool){const d=2-cnt(m&F);if(d>0)R[d].add(m&~F);}
for(const d of [2,1])for(const x of [...R[d]].sort((a,b)=>cnt(a)-cnt(b)))
 if(!E.some(([y,j])=>j>=d&&(x&y)===y))E.push([x,d]);
E.sort((a,b)=>cnt(a[0])-cnt(b[0]));
const seen=new Set();
function can(w,k){
 if(seen.has(w))return false;seen.add(w);
 let pick=null,used=0n,lb=0;
 for(const [m,j] of E){
   const d=j-cnt(w&m);if(d<=0)continue;
   if(d>k)return false;
   const u=m&~w;
   if(!(used&u)){used|=u;lb+=d;if(lb>k)return false;}
   if(!pick||cnt(u)-d<cnt(pick[0])-pick[1])pick=[u,d];
 }
 if(!pick)return true;
 const [u,d]=pick;
 function branch(m,w,j){
   if(!j)return can(w,k-d);
   while(m){const x=m&-m;m^=x;if(branch(m,w|x,j-1))return true;}
   return false;
 }
 return branch(u,w,d);
}
const extra=[1,11,27,29,45,47,55,73,81,83,99,101,117,127,129,139,157,173,175,183,201,209,211,227,245,255]
 .reduce((b,a)=>b|bit(a),0n);
if(E.length!==1666||can(0n,25)||cnt(F|extra)!==50||
   ![...pool].every(m=>cnt(m&(F|extra))>=2))throw Error('optimum');
const v=[1,11,113,27,100,29,84,46,333,332,73,57,264,296,24];
const score=A.map(a=>Math.min(...v.map(x=>circ(x*a,512))));
if(score.filter(x=>x>=39).length!==1||score[34]!==47)throw Error('upper margin');
```

The certificate uses coherent normalized speed lifts and fixed physical times only. It does not assert the unrestricted Lonely Runner conjecture.
