# Exact forward parity on the reciprocal square-drop rays

In the two reciprocal **four-odd** Pell models, the [signed exponent reflection](https://github.com/eliottcassidy2000/math/blob/8042b336abac8a4ad606409969f7e1c1935d51e6/research/collatz-reciprocal-square-drop-global-pell-phase-reflection.md) preserves forward parity in the **same temporal order**, not reversed. The reflected signed root is unchanged. Moreover, every finite post-drop word has an exact phase period on each positive ray:

| Conic | Forced prefix from the square first drop | Free exponent coordinate |
|---|---|---|
| X²−290Y²=754 | 101 | marked index h |
| X²−59Y²=−23 | 10101 | j=(h−e)/2 in either h-parity e |

An m-bit suffix occurs exactly once in the indicated coordinate modulo 2^m, in each ray. In the 59 conic there are two occurrences per h period 2^(m+1), one in each parity. Reflection h↦−1−h swaps those two parities and sends j↦−1−j.

## Exact shifts

Use the [positive norm](https://github.com/eliottcassidy2000/math/blob/e027ed462771fd44874fd7852e693527fffa7f92/research/collatz-earliest-square-chord-square-drop-two-pell-orbits.md) and [negative norm](https://github.com/eliottcassidy2000/math/blob/1237d90748f2fe01099ce0d64a4ed156737fc8e5/research/collatz-square-drop-rival-sum-exact-two-rays-reverse-phase-veto.md) ray normalizations. Write U=A+B√D for the marked sixth power. For any norm-one stride with A≡1 mod4 and 4|B, its k-th power has v₂(B_k)=v₂(B)+v₂(k): the first binomial term dominates at odd powers, and doubling uses B_2k=2A_kB_k. The norm identity gives v₂(A_k−1)=v₂(D)+2v₂(B_k)−1.

For 290 the drop root d=X/58 and Y are odd. We have v₂(B)=2 and A≡1 mod4. The change in d across a phase difference k is (A_k−1)d+5B_kY, so its valuation is 2+v₂(k). The sum of the two roots has valuation 1. Since d²≡1 mod8 the word starts 101, at which point the landing is (9d²+7)/8. Its difference valuation is exactly v₂(k).

For 59 let d=Y. Both marked starts have d≡±1 mod16 and v₂(X)=1. These are invariant under U: A≡7 and B≡12 mod16, so d transforms by d↦7d+8≡−d mod16 on these two residues. The stride U² has scalar coefficient 1 mod4 and radical coefficient of valuation 3. On either parity of h, a step difference k in j changes d by (A′_k−1)d+B′_k X, where the latter term has exact valuation 4+v₂(k) and dominates. The root sum has valuation 1. Now d²≡1 mod32, the initial word is 10101, and the landing is (27d²+37)/32. Again its difference valuation is v₂(k).

An integer-valued map with this difference law permutes each dyadic residue ring. The m-step parity coding of the shortcut T also permutes residues modulo 2^m: flipping the next high bit of its input preserves previous parities and flips the next one. So reflecting to a congruent positive index realizes the same *ordered* word at every fixed precision. This does not identify positive orbit heights, reverse the dynamical map, or give a uniform transport of the entire infinite positive trajectory.

## Replay

```js
const data=[
 [290n,[579n,34n],[[58n,3n],[4002n,235n]],[4,1],'101'],
 [59n,[530n,69n],[[6n,1n],[891n,116n]],[2,3],'10101']
];
const v=n=>{if(n===0n)return Infinity;let k=0;while(!(n&1n)){n>>=1n;k++;}return k;};
function word(n,j){let s='';while(j--){const b=n&1n;s+=b;n=b?(3n*n+1n)/2n:n/2n;}return s;}
for(const [D,E,R,m,W] of data){
 const mul=([a,b],[c,d])=>[a*c+D*b*d,a*d+b*c];
 function pow(a,k){let z=[1n,0n];for(;k;k>>=1){if(k&1)z=mul(z,a);a=mul(a,a);}return z;}
 const U=pow(E,6), start=R.map((r,i)=>mul(r,pow(E,m[i])));
 if(v(U[1])!==2||D===290n&&U[0]%4n!==1n||D===59n&&(U[0]%16n!==7n||U[1]%16n!==12n))throw Error('stride');
 const root=([X,Y])=>D===290n?X/58n:Y;
 for(let e=0;e<(D===290n?1:2);e++){
  const s=D===290n?1:2;
  for(let b=1;b<=7;b++){
   const F=Array.from({length:2**b},(_,j)=>start.map(r=>{
    const x=root(mul(r,pow(U,e+s*j)));return word(x*x,W.length+b);
   }));
   for(let i=0;i<2;i++)if(F.some(w=>!w[i].startsWith(W))||new Set(F.map(w=>w[i])).size!==2**b)throw Error('word register');
   for(let j=0;j<F.length;j++){
    const h=e+s*j, hR=(D===290n?2**b:2**(b+1))-1-h;
    const d=root(mul(start[1],pow(U,hR)));
    if(F[j][0]!==word(d*d,W.length+b))throw Error('same-order reflection');
   }
  }
 }
}
```
