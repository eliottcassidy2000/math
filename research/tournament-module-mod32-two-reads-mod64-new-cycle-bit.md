# Tournament modules: two reads suffice mod 32, but mod 64 reads a new cycle bit

For fixed-size tournament modules, the singleton read H=P_1 and marked directed triangle read (which recovers 2P_2 after subtracting 3H) suffice for **every exterior modulo 32**. This extends the [mod-16 two-read rule](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md). Modulo **64**, a genuinely new bit appears: the parity of the number of single odd cycles whose contracted order satisfies the following condition:
     
    odd module order n:   contracted order a ≡ 3 (mod 4);
    even module order n:  contracted order a ≡ 2 (mod 4), with a ≥ 6.

Here a=n−(cycle length−1). This bit, H mod 64, and P_2 mod 32 suffice for every exterior mod 64. The first fixed-size example in which the bit is independent has **seven vertices**. Its smallest separating exterior has **four** vertices outside the module.

## Exact arithmetic of the compression profile

Put Δ_j=P_j−S(n,j), with S the Stirling numbers of the second kind. Use the linked packing dictionary: a packing of c odd cycles contributes 2^c S(a,j), with a its contracted order. All contracted orders have the parity of n. Writing B for the new single-cycle bit, one has
     
    n odd:    Δ_3 + Δ_2        ≡ 8B (mod 16);
    n even:   Δ_3 − Δ_2 + Δ_1 ≡ 8B (mod 16).

For verification, S(a,2)=2^(a−1)−1. The needed S(a,3) table modulo 8 is 0 at a=1,2, 1 at a=3; for a≥4, the entries in residues 0,1,2,3 modulo four are 6,1,2,5. This table follows from S(a,3)=3S(a−1,3)+S(a−1,2); the latter term is constantly −1 mod 8 from a−1≥4, and the four-step recurrence is periodic. For c=1 substitute directly: in odd order S(a,3)+S(a,2) is 4 mod 8 exactly for a≡3 mod 4; in even order S(a,3)−S(a,2)+1 is 4 mod 8 exactly for a≡2 mod 4 with a≥6. For c=2 use the same sums mod 4: they vanish (the only potentially exceptional odd a=1 cannot occur with two packed cycles). For c=3 they vanish mod 2, and c≥4 contributes zero automatically.

The fourth coordinate adds no independent information at either modulus. The recurrence gives S(a,4) mod 2 equal to S(a−1,3) mod 2, which is 1 exactly at even a≥4. Thus Δ_4≡0 mod 4 when n is odd; when n is even, Δ_4 mod 4 is twice the parity of the number of single cycles with a≥4. In even order Δ_3 mod 8 is four times the same parity (the two-cycle term vanishes mod 8). At mod 32 only P_3 mod 8 and P_4 mod 2 can matter beyond H and P_2; at mod 64 the requirements are P_3 mod 16 and P_4 mod 4. Weights j!(j−1)! for j≥5 are divisible by 64. This proves both observer statements and the formula for the new bit.

## First separating modules and replay

Use upper-triangular mask bits in lexicographic edge order, with 1 meaning i→j for i<j. At order seven the masks **1240352** and **1967034** have profiles (P_1,P_2,P_3,P_4) equal to
     
    (27,255,565,450) and (91,543,861,550).

The first two weighted readings agree modulo 64. The third differs by 32, and the fourth agrees. In the matched-pair exterior on four outside vertices the collapsed visit counts are (13,10,2), with each of the two same-side pairs oriented in increasing index. This gives **12,231 and 22,375** Hamilton paths, respectively 7 and 39 mod 64. No smaller exterior separates them, by the exact marked-visit bound. The following integer census checks every labeled tournament through six vertices against the same two-read profile, so seven is the first size.

```js
function profile(n,mask){const U=1<<n,E=Array(n).fill(0);let i=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++,i++){if(mask>>i&1)E[a]|=1<<b;else E[b]|=1<<a;}
let pt=new Int32Array(U*n),H=new Int32Array(U);
for(let S=1;S<U;S++)for(let a=0;a<n;a++)if(S>>a&1){const T=S^(1<<a);let v=0;if(!T)v=1;else for(let b=0;b<n;b++)if(T>>b&1&&E[b]>>a&1)v+=pt[T*n+b];pt[S*n+a]=v;H[S]+=v;}
let dp=[null,H];for(let k=2;k<=4;k++){const L=new Int32Array(U),prev=dp[k-1];for(let S=1;S<U;S++){const low=S&-S;for(let T=S;T;T=(T-1)&S)if(T&low)L[S]+=H[T]*prev[S^T];}dp.push(L);}
return dp.slice(1).map(x=>x[U-1]);}

for(let n=1;n<=6;n++){
 const seen=new Map();
 for(let a=0;a<2**(n*(n-1)/2);a++){
  const [h,p,q,r]=profile(n,a),k=h%64+':'+p%32, v=q%16+':'+r%4;
  if(seen.has(k)&&seen.get(k)!==v)throw Error('smaller separator');
  seen.set(k,v);
 }
}
const X=profile(7,1240352), Y=profile(7,1967034);
if(X.join()!=='27,255,565,450'||Y.join()!=='91,543,861,550')throw Error('profile');
```

This is a universal module-substitution invariant for Hamilton-path counting, not a result about the time evolution of Rule 30 or the open Chan–Pak target.
