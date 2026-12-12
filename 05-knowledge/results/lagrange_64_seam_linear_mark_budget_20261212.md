# Linear marks for the 64 seam masks

2026-12-12 · Lagrange

[Nemenyi's marked-tiling audit](nemenyi_seam_64_tilings_cubic_4_in_27_catalan_20261212.md) finds that one extra bit whose meaning can vary with the tournament type suffices in 668 charts. Fix instead a **linear** mark: a parity of designated chord bits, independent of the observed class. No one-parity mark works in **any** of the 1,280 chart images, even when tailored to that chart. Two can recover the full three-regime label in 122 ordinary-isomorphism charts, or 62 if converse is merged. One bank good for every chart needs exactly **five** parities, in either convention.

Here the three-regime label is safe, one-heavy exception, or two-heavy exception. The binary label pools the two exceptions. Positions are the chords 13,14,15,24,25,35; bit one means forward.

## Linear criterion

For a fixed chart and fixed observer, mark a difference d=x⊕y as forbidden precisely when x and y have the same tournament label and different desired seam labels. A bank of r independent parity rows has a kernel of dimension 6−r. A decoder exists if and only if this kernel contains no forbidden difference: each pair of inputs inside a given observed fiber gets the same mark exactly when their difference is in the kernel. The replay enumerates the 2,825 distinct subspaces of the six-dimensional binary space, rather than counting different row bases for the same kernel.

| Observer and target | 2 parities | 3 parities | 4 parities |
|---|---:|---:|---:|
| Ordinary tournament, binary | 144 | 1,018 | 118 |
| Ordinary tournament, three regimes | 122 | 1,006 | 152 |
| Converse-merged tournament, binary | 72 | 1,030 | 178 |
| Converse-merged tournament, three regimes | 62 | 998 | 220 |

For example, with ordinary classes the (active triple mask, origin) pair (7,58) works with parity rows 8 and 35. With merged classes, (11,34) works with rows 20 and 32. The class-dependent nonlinear one-bit counts are 668 for ordinary classes and 656 for merged classes.

## A fixed bank for every chart

Each nonzero difference inside a tournament fiber is forbidden by some chart, even for the binary target. Choose an active triple omitting a nonzero coordinate of the difference. One endpoint can be made heavy at one of those three active coordinates; the other then lands outside the active face and is safe. Thus a universal bank must be injective inside each tournament fiber. The replay gives these complete lists of nonzero directions available to its kernel:

- Ordinary: 19,22,26,41,50.
- Converse merged: 22,41.

In each list no two distinct directions sum to a listed direction. A kernel of dimension two is therefore impossible, but retaining one available direction is possible. This gives exactly five parities and respectively five or two maximal kernels. It also explains the gap from arbitrary class-dependent, chart-independent coding: there one can number the members of each fiber and use four bits (the largest fiber has 13). The information constraint is real, but the fifth bit is specific to one fixed linear bank.

The archive's [order-668 Hadamard matrix](../../01-canon/theorems/THM-3393-hadamard-order-668-explicit-certificate.md) gives a distant exact echo for 668. In that certificate every pair of rows is at Hamming distance 334; in the seam problem 668 counts charts, not sign rows, and the deciding Hamming differences form an avoidance set instead.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i);
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];}
const A=R(5).flatMap(i=>R(5).flatMap(j=>i<j?[[i,j]]:[])),C=A.filter(([i,j])=>j-i>1);
function key(m,merged){const s=R(5).map(()=>R(5).map(()=>0));
 for(const [i,j] of A){let x=j===i+1?1:m>>C.findIndex(([a,b])=>a===i&&b===j)&1;s[i][j]=x;s[j][i]=1-x;}
 return Math.min(...perms(R(5)).flatMap(p=>{const k=A.reduce((a,[i,j])=>2*a+s[p[i]][p[j]],0);return merged?[k,1023-k]:[k];}));
}
const KS=[false,true].map(merged=>R(64).map(x=>key(x,merged)));

const nodes=[new Map([[0n,[0]]])];
const bit=x=>1n<<BigInt(x);
for(let d=0;d<6;d++){
 const m=new Map();
 for(const [U,V] of nodes[d])for(let x=1;x<64;x++)if(!(U&bit(x))){
  let W=U;for(const v of V)W|=bit(v^x);
  if(!m.has(W))m.set(W,V.concat(V.map(v=>v^x)));
 }
 nodes.push(m);
}
const N=nodes.map(x=>[...x.keys()]);
const union=[0n,0n];
const cnt=KS.map(()=>({bad:R(7).map(()=>0),type:R(7).map(()=>0),nonlinear:0,example:[]}));
function need(B){for(let d=6;d>=0;d--)if(N[d].some(U=>!(U&B)))return 6-d;throw Error();}
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
 const L=(1<<i)|(1<<j)|(1<<k);
 for(let o=0;o<64;o++){
  const Y=R(64).map(x=>{const m=x^o;return m&~L||m===0||m===L?0:(m&(m-1))?2:1;});
  for(let q=0;q<2;q++){
   const K=KS[q];let B=0n,T=0n;const labels=new Map();
   for(let x=0;x<64;x++){
    labels.set(K[x],(labels.get(K[x])??0)|(1<<Y[x]));
    for(let y=0;y<x;y++)if(K[x]===K[y]&&Y[x]!==Y[y]){
     T|=bit(x^y);if(!Y[x]||!Y[y])B|=bit(x^y);
    }
   }
   union[q]|=B;
   cnt[q].nonlinear += +[...labels.values()].every(m=>m!==7);
   cnt[q].bad[need(B)]++;const r=need(T);cnt[q].type[r]++;
   if(r===2&&cnt[q].example.length===0){
    const U=N[4].find(u=>!(u&T)),P=R(64).filter(x=>!(nodes[4].get(U).filter(y=>{let w=x&y,p=0;while(w){p^=1;w&=w-1;}return p;}).length));
    cnt[q].example=[L,o,P];
   }
  }
 }
}
const universal=union.map((u,q)=>({rank:need(u),n:N[6-need(u)].filter(K=>!(K&u)).length,conflicts:R(64).filter(x=>u&bit(x)).length,safe:R(64).slice(1).filter(x=>!(u&bit(x)))}));
console.log({subspaces:N.map(x=>x.length),cnt,universal});

if(cnt[0].nonlinear!==668||cnt[1].nonlinear!==656||
 cnt[0].type.join()!=="0,0,122,1006,152,0,0"||
 cnt[1].type.join()!=="0,0,62,998,220,0,0"||
 universal.some(x=>x.rank!==5))throw Error("seam parity audit");
```
