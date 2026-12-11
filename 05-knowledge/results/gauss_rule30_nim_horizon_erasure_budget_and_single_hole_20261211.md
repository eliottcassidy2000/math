# Repeated Rule 30–Nim horizons: exact deletion budgets and the one-hole law

**Proved at cyclic width 8, no refresh, distinct nonzero Nim weights.** [Weil's repeated-pass census](weil_rule30_nim_repeated_pass_exact_horizons_20261211.md) identifies when all 255 weights work. Here is how many can be deleted adversarially, and what happens when *even one* is missing at the two rigid horizons. This is an exact joint-Walsh statement, not a claim about the single-seed sequence.

For each positive horizon \(h\), let \(d_h\) be the minimum number of weights that kill any one nonconstant joint Walsh character of the old and \(h\)-pass readings. Then:
- Full distinct bank stays exactly jointly uniform after **any** \(e\) deletions iff \(e<d_h\).
- The maximal feasible erasure allowance over **all** distinct banks is \(d_h-1\), if \(d_h>0\). If \(d_h=0\), no bank works even without erasures.
- At horizons 29 and 40, and their repeats modulo 40, **all 255 distinct weights are necessary**. Remove one weight: exactly one nonconstant joint mode remains. Both individual marginals are still uniform.
- In particular horizon 1 tolerates 153 arbitrary deletions from full, horizon 2 tolerates 80, and horizon 3 only 26.

Here is the exact table, in horizon order. Row 0 is included for reference (the reads coincide). Repeat rows 16–55 periodically after 55.

```text
 0– 9:   0 154 81 27 16 17  0  0  2 13
10–19:   5  10  9  0  0  2  4 10 13  0
20–29:  14   6  9 11  7  8  4 13 11  1
30–39:  16   4  9 15  6  8  3 14 15  2
40–49:   1   2 15 13  4  8  0 15 13  0
50–55:  14   4 13 12  2  8
```

## Why the table and local exceptions suffice

Let \(Z_h(a)\) be the set of weights with zero single-row Walsh factor for the normalized mask \((a,1)\); masks use the binary Nim basis. A nonzero output mask can always be taken to 1 by one unique transposed field multiplication, and its whole weight bank is simultaneously rescaled. Thus the actual obstruction sets are the multiplicative translates of \(Z_h(a)\). Output mask zero and nonzero old mask is always killed by every nonzero row, as the initial row is uniform. Therefore the table is \(\min_a|Z_h(a)|\). A bank must hit every translated set. An adversary can always delete the intersection with any minimum set, whereas each translated set remains hit if fewer than \(d_h\) weights are lost from full. The finite table uses the same map period as Weil.

At h=29 there is exactly one normalized singleton set, \(Z_{29}(8)=\{75\}\). At h=40 the only one is \(Z_{40}(1)=\{75\}\). For each *specific* missing weight a unique scale moves one of these singleton sets onto the hole. All other translated zero sets meet the retained 254 rows. Thus the probability mass on read pair \((z,z')\) is exactly
\[
 2^{-16}\left(1+\gamma_h(-1)^{A\cdot z+B\cdot z'}\right)
\]
with \((A,B)\) that rescaled normalized pair. The factor \(\gamma_h\) is the product of the 254 nonzero normalized factors and depends on \(h\) but not the hole. At h=40 the two masks are identical, so the sole surviving read is one parity of the XOR difference; at h=29 they are distinct. Both are nonzero, proving uniform marginal laws even though the joint law fails.

For a two-point zero set, its multiplicative translates are the edges of disjoint cycles, and force a vertex cover. If the ratio of the two weights has order \(L\), there are \(255/L\) cycles and this alone gives bank size \((255+255/L)/2\). With one arbitrary erasure every edge must be bought at both ends, so full is uniquely necessary at horizons 8, 15, 39, 41 and 54. Without erasures the cycle bound is not always sharp: at h=8 and h=15 the cycle has length 255, and any complement of a minimum cover is a rotation of \(0,2,\ldots,252\) in cycle order (there is exactly one gap of size 3). Such a complement misses another whole translated zero set in both cases. In generator-18 exponents the two steps are 103 and 46; take normalized old masks 249 and 1, respectively, and translate their zero sets by exponent 6. Thus 128 rows fail at both horizons, giving a lower bound of 129 without claiming it is attained.

The finite replay computes integer Walsh transforms and uses only residues/permutations for the certificates. It checks all \(56\cdot256\cdot255\) normalized row factors.

```js
const N=256,p=new Uint8Array(N);for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function m(a,b,n=8){if(n===1)return a&b;const h=n>>1,L=(1<<h)-1,A=a&L,B=a>>h,C=b&L,D=b>>h,bd=m(B,D,h);return (m(A,C,h)^m(1<<(h-1),bd,h))|((m(A,D,h)^m(B,C,h)^bd)<<h)}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{let z=0;for(let i=0;i<8;i++)z|=p[m(w,1<<i)&a]<<i;return z;}));
const R=Array.from({length:N},(_,x)=>((x<<1|x>>7)^(x|(x>>1|(x&1)<<7)))&255);
const amp={};let f=Array.from({length:N},(_,i)=>i), rows=[];
for(let h=0;h<56;h++){
 const W=Array.from({length:N},(_,b)=>{const a=Int16Array.from(f,x=>p[x&b]?-1:1);for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){const u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;}return a;});
 const zs=Array.from({length:N},(_,a)=>Array.from({length:255},(_,i)=>i+1).filter(w=>W[T[w][1]][T[w][a]]===0));
 if(h===29||h===40){
  const a=h===29?8:1, v=Array.from({length:255},(_,i)=>i+1)
    .filter(w=>w!==75).map(w=>BigInt(W[T[w][1]][T[w][a]]));
  amp[h]=v.reduce((x,y)=>x*y,1n);
 }rows.push(zs);f=f.map(x=>R[x]);
}
const d=rows.map(z=>Math.min(...z.map(s=>s.length)));
const expected="0,154,81,27,16,17,0,0,2,13,5,10,9,0,0,2,4,10,13,0,14,6,9,11,7,8,4,13,11,1,16,4,9,15,6,8,3,14,15,2,1,2,15,13,4,8,0,15,13,0,14,4,13,12,2,8";
if(d.join(",")!==expected)throw Error("distance");
for(const [h,a] of [[29,8],[40,1]]){
 const z=rows[h].flatMap((s,a)=>s.length===1?[[a,s[0]]]:[]);
 if(String(z)!==a+",75"||!amp[h])throw Error("singleton");
}
const E=[1];for(let i=1;i<255;i++)E.push(m(E[i-1],18));
if(new Set(E).size!==255)throw Error("primitive");
for(const [h,a,u,c] of [[8,13,249,103],[15,97,1,46]]){
 const z=rows[h][a], s=new Set(Array.from({length:127},(_,i)=>2*i*c%255));
 if(z.length!==2||(E.indexOf(z[1])-E.indexOf(z[0])+255)%255!==c
    ||!rows[h][u].every(w=>s.has((E.indexOf(w)+6)%255)))throw Error("cycle repair");
}
console.log({checked:56*256*255,distances:expected,signs:[amp[29]<0n?-1:1,amp[40]<0n?-1:1]});
```
