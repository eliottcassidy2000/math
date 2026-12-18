# At modulus 256 the fourth tournament read gains a spanning-cycle bit, but no fifth read is needed

Extend the [mod-128 spanning-cycle register](https://github.com/eliottcassidy2000/math/blob/26f41b30b46b7b815333c92e55dcde3c2d66c87a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md) and the [weighted exterior characterization](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md). For fixed module size, modulo 256 the first **three** matched probes suffice at even size. At odd size, adding the number of spanning directed cycles **mod 16** gives a complete bank. No fifth or sixth visit reading brings independent data.

The refinement from spanning cycles mod 8 to mod 16 is genuinely necessary, already at **nine vertices**, the smallest possible size. There are two nine-vertex modules that agree in every exterior modulo 128 and agree at the first three matched probes modulo 256, but the matched six-outside exterior gives **35 vs. 163 mod 256**. Their spanning-cycle counts are **133 and 29**, differing by 8 mod 16.

## Evaluation proof

Let ΔP denote the difference of equal-order cycle-compression polynomials. All coefficients of ΔP are even, all exponents have the parity of the common order n, and the leading term cancels. Write C_a for the coefficient of z^a. By the unit-triangular Newton change, the weighted visit tests can be written (j−1)! ΔP(j). Only j≤6 can survive modulo 256, since j!(j−1)! is divisible by 256 for j≥7.

Assume the first three reads agree, so ΔP(1), ΔP(2), 2ΔP(3) vanish mod 256. For j=5 write a=n−2s in each packing term. Since 25^(−1)≡1+8 mod 32,
     
    24ΔP(5) ≡ 24·5^n ΔP(1) + 192·5^n ΔΣ_C 2^|C| s(C) (mod 256).

The weighted sum difference is zero mod 4 by the mod-64 third-read result: this is precisely the length-3-mod-4 cycle parity after dividing by two. Thus the fifth read vanishes.

At even order ΔP(2)≡4C_2 mod 32, so C_2 is divisible by 8. The fourth and sixth evaluations reduce respectively to 96C_2 and 120·36C_2 modulo 256 (higher even exponents vanish), and are both zero. At odd order the fourth read reduces to 24C_1=48Δs_n, where s_n counts spanning cycles. Thus it reads s_n mod 16. When it agrees, C_1 is divisible by 32. Reduction of ΔP(2) modulo 64 then gives 8C_3≡0 mod 64, using evenness of the higher coefficients. In the sixth read only C_1 and C_3 can contribute; divisibility by 32 and 8 respectively kills both. This proves completeness.

## Witnesses and census

Lexicographic upper-edge bit convention: 1 means i→j for i<j. The profiles below count unordered path covers of sizes 1 through 4.

| Modulus isolated | Nine-vertex mask | Profile | Spanning cycles |
|---:|---:|---|---:|
| 128 | 18876835716 | 1779,13395,29765,28610 | 107 |
| 128 | 5986760497 | 1267,10323,24741,25350 | 71 |
| 256 only | 54655022204 | 2215,16179,34493,31770 | 133 |
| 256 only | 1641983493 | 935,9267,23869,25090 | 29 |

In the same six-outside matched exterior, the collapsed visit counts are (91,101,44,6). These give residues 39 and 103 mod 128 for the first pair, and 35 and 163 mod 256 for the second. No exterior having fewer than six outside vertices can separate the second pair mod 256 by the visit theorem. The replay generates all isomorphism classes through seven vertices by adjoining one vertex in all ways, then canonicalizing among orders with sorted outdegrees. Such orders suffice because isomorphisms preserve outdegree. The odd-size census finds no smaller witness, and the even-order proof handles eight.

```js
function profile(n,mask){const U=1<<n,E=Array(n).fill(0);let i=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++,i++){if(Math.floor(mask/2**i)%2)E[a]|=1<<b;else E[b]|=1<<a;}
let pt=new Int32Array(U*n),H=new Int32Array(U);
for(let S=1;S<U;S++)for(let a=0;a<n;a++)if(S>>a&1){const T=S^(1<<a);let v=0;if(!T)v=1;else for(let b=0;b<n;b++)if(T>>b&1&&E[b]>>a&1)v+=pt[T*n+b];pt[S*n+a]=v;H[S]+=v;}
let dp=[null,H];for(let k=2;k<=4;k++){const L=new Int32Array(U),prev=dp[k-1];for(let S=1;S<U;S++){const low=S&-S;for(let T=S;T;T=(T-1)&S)if(T&low)L[S]+=H[T]*prev[S^T];}dp.push(L);}
return dp.slice(1).map(x=>x[U-1]);}
function canon(E){
 const n=E.length,P=Array.from({length:n},(_,i)=>i);
 const deg=i=>E[i].toString(2).split('1').length-1,ds=P.map(deg);
 const target=ds.slice().sort((x,y)=>x-y);
 let best=Infinity,a=[];
 function rec(used){if(a.length===n){let b=0,s=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,s*=2)if(E[a[i]]>>a[j]&1)b+=s;
  if(b<best)best=b;return;}
 for(let i=0;i<n;i++)if(!(used>>i&1)&&ds[i]===target[a.length]){a.push(i);rec(used|1<<i);a.pop();}
 }rec(0);return best;
}
function adj(n,mask){let E=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++){if(Math.floor(mask/2**k)%2)E[i]|=1<<j;else E[j]|=1<<i;}return E;}
function cycle(n,mask){const E=adj(n,mask);let z=0;
 function go(v,S){if(S===(1<<n)-1){if(E[v]&1)z++;return;}
 for(let b=E[v]&~S;b;b&=b-1){const q=b&-b;go(31-Math.clz32(q),S|q);}}
 go(0,1);return z;
}
let old=[0],sizes=[1];
for(let n=2;n<=7;n++){const set=new Set;
 for(const x of old){const B=adj(n-1,x);for(let a=0;a<1<<(n-1);a++){const E=[...B,a];for(let i=0;i<n-1;i++)if(!(a>>i&1))E[i]|=1<<(n-1);set.add(canon(E));}}
 old=[...set];sizes.push(old.length);
 const H=new Map(),J=new Map;for(const x of old){const [a,b,c,d]=profile(n,x),k=[a%128,b%64,c%32].join();if(H.has(k)&&H.get(k)!==d%8)throw Error('small witness');H.set(k,d%8);const u=[a%256,b%128,c%64].join();if(J.has(u)&&J.get(u)!==d%16)throw Error('small mod-256 witness');J.set(u,d%16);}
}
if(sizes.join()!=="1,1,2,4,12,56,456")throw Error('class count');
const masks=[18876835716,5986760497,54655022204,1641983493];
const out=masks.map(a=>[a,profile(9,a),cycle(9,a)]);

if(JSON.stringify(out)!=='[[18876835716,[1779,13395,29765,28610],107],[5986760497,[1267,10323,24741,25350],71],[54655022204,[2215,16179,34493,31770],133],[1641983493,[935,9267,23869,25090],29]]')
 throw Error('witness');
```

This is the fixed-order substitution problem, not Rule 30's evolution or the Chan–Pak conjecture.
