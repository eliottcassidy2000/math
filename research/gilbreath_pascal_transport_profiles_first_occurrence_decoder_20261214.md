# First occurrence of every transport profile, not just the last one

The [Pascal-language identification](https://github.com/eliottcassidy2000/math/blob/c213eb56925a2367d80d071adaf2fa3066357210/research/gilbreath_wall_profiles_pascal_language_exact_dictionary_and_dyadic_horizon_20261214.md) counts the profiles and gives the final horizon for dyadic widths. The binary grammar also yields a linear-time decoder that returns the first possible occurrence and a realizing gate for any profile. Its counting recurrence gives the exact horizon distribution and last horizon at **every** width without searching the cones.

Use descending words v_k=w_i(n−k), k=0,...,L−1, with w_i(u)=1 iff u≥0 and u&i=i. A nonzero word's earliest physical horizon is 1+the least n. Once n is known, one realizing gate at ceiling T=n+1 is (a=1,i); it remains realizable at larger T by increasing a.

## Unique descent away from constants and singletons

For n=2h+e the low bits of i give exactly four inverse cases:
- i=2j, e=1: duplicate pairs starting at k=0, collapse to the child beginning at h.
- i=2j, e=0: keep k=0 single, duplicate pairs starting at k=1, collapse to the child beginning at h.
- i=2j+1, e=1: zero at all odd k; take the even positions, beginning at h.
- i=2j+1, e=0: zero at all even k; take the odd positions, beginning at h−1.

Discard any violated constraint. Two duplication phases meet only at constants. Duplication and a sparse phase meet only on zero or a singleton at a free endpoint, since both entries of an internal pair must agree and at least one is forced zero. If both ends are free they have opposite parity, so only one can survive in the sparse phase. The two sparse phases meet only at zero. Thus any other word admits *at most one* inverse rule; if none applies it is not in the language. The child lengths are at most floor(L/2)+1 and at least two for these nonterminal words, so total cost is linear. The inverses reconstruct n and i from the earliest child: use n=2n_child+e except in the last case n=2n_child+2.

At all-ones take n=L−1,i=0. A singleton at k=d first occurs at n=f(d)=d+P−1 with i=P−1, where P is the smallest power of 2 strictly greater than d. To prove the lower bound, write u=n−d for its first one. If 0≤u<P−1, some low bit beneath P is zero. Setting it to one preserves the submask condition and puts another one within P/2≤d positions, contradiction (d=0 is immediate). At u=P−1, supersets of i recur with period P, so no other one is inside the window. All zero can be included as the formal zero profile.

## Histogram of first appearances

Let A_L(z) sum z^n over nonzero length-L profiles, with n the first last-coordinate index. Then A_1=1, A_2=1+z+z², and for L≥3, m=floor(L/2), c=ceil(L/2),
```
A_L(z)=2z A_c(z²)+A_(m+1)(z²)+z² A_m(z²)
       − z − z^L − z^(2 f(m)+(L mod 2)).
```
The positive terms are the four inverse cases. Exactly three nonzero patterns double-count: the leading singleton (remove its slower exponent 1), the all-one word (remove exponent L), and the final singleton (remove the slower or tied exponent 2 f(m)+(L mod 2)). The largest occupied exponent plus one is the exact universal horizon. The widths at each recursion level are at most three neighboring integers because the map uses only floor(x/2), ceil(x/2) and floor(x/2)+1. Their degrees are O(L) at top and halve up to a constant thereafter (also follows from the known factor representations by ceiling 4M−1). The memoized histogram takes O(L) arithmetic operations on O(log L)-bit coefficients. Its value at 1 is the nonzero dictionary count L²−L+1. Some non-dyadic final horizons: width 9→24, 17→48, 26→81, 100→323, 1000→3015.

91,650 profile locations including zero and all 91,585 nonzero histogram entries counted by multiplicity were checked through width 65. This prices physical transport *possibility*; actual prime-chart activation is separate.

Archive routes: [Frobenius orbit addresses](https://github.com/eliottcassidy2000/abstract-structures/commit/47f7ce6ac33affcc82fb6516bad99842f66fe5fb) suggest recursing on the address and then lifting a witness; [non-dyadic pulse addresses](https://github.com/eliottcassidy2000/abstract-structures/commit/7cd1a3d5306f3eb3c6aeb744a288d49ef31473a0) suggest explicitly marking unmatched endpoints instead of padding away their effect; [tournament cut address loss](https://github.com/eliottcassidy2000/abstract-structures/commit/c2333f4f505d6d920984890ea9ed12067b7738f5) motivates distinguishing abstract recognition from the first physical location.

```js
function singleton(d){let h=1;while(h<=d)h*=2;return d+h-1;}
const memo = new Map([[1,[1]],[2,[1,1,1]]]);
function hist(L){
 if(memo.has(L))return memo.get(L);
 let m=L>>1,c=Math.ceil(L/2),A=[];
 function add(U,k,scale){U.forEach((v,j)=>A[2*j+k]=(A[2*j+k]??0)+scale*v);}
 add(hist(c),1,2);add(hist(m+1),0,1);add(hist(m),2,1);
 for(let j of [1,L,2*singleton(m)+(L&1)])A[j]=(A[j]??0)-1;
 let z=Array.from({length:A.length},(_,i)=>A[i]??0);
 if(z.some(x=>x<0)||z.reduce((u,v)=>u+v,0)!==L*L-L+1)throw Error(L);
 memo.set(L,z);return z;
}
let total=0;
for(let L=1;L<=65;L++){
 let seen=new Set(),A=hist(L),B=Array(A.length).fill(0);
 for(let n=0;n<A.length;n++)for(let i=0;i<=n;i++){
   let k=0n;for(let d=0;d<L;d++)if(n-d>=i&&((n-d)&i)===i)k|=1n<<BigInt(d);
   if(k&&!seen.has(k)){seen.add(k);B[n]++;total++;}
 }
 if(B.join()!=A.join())throw Error(JSON.stringify({L,A,B}));
}
console.log({total,sample:[9,17,26,64,100,1000].map(L=>{let A=hist(L);return [L,A.findLastIndex(x=>x>0)+1]})});
```
