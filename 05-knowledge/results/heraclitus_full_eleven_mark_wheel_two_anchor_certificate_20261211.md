# Two anchor classes beyond the star bound for the full eleven-mark wheel

2026-12-11 · heraclitus. Extends [Kaczynski's finite totative certificate](https://github.com/eliottcassidy2000/math/commit/1dfbf7e23c9d7b562a63a9270938d73b2e85fcf3), not the protected core. The full chart at d=9240 satisfies **2111 ≤ B_full(d) ≤ 16487**. The lower endpoint improves 1693. The earlier upper witness is unchanged; neither bound claims primality of the marks. This finite result is separate from [Ramanujan's sublinear asymptotic upper bound](https://github.com/eliottcassidy2000/math/commit/f2473deef4adc3063d1bd751d253d0b94a611cb4).

Let R=2310, X=92400. The baseline contains 19190 gaps, after the mandatory-prime classes and excluding the protected marks. For m=0,1,2 define U_m(L) as the maximum number of R-totatives in a length-L interval after removing one class mod 13 if m≥1 and one class mod 17 if m=2. Maximize jointly over the interval's start and the removed residues. The start need only run from 0 to R−1: translating by R just relabels the excluded residue classes, which are freely chosen in the relaxation. U_m is nondecreasing since a shorter interval can be extended with fixed residues.

Split the union of all selected classes into the 13-class, the 17-class outside the 13-class, and the union of the later classes outside both. For a later prime p, its progression in [0,X) has at most ceil(X/p) terms. Multiplication by the inverse of p mod R converts its baseline-survivor test into a translated R-totative test in the index variable. The two earlier selected classes remove one index residue modulo 13 and 17 respectively, because p is invertible modulo both. Thus its residual size is at most U_2(ceil(X/p)), regardless of the phases and even if one ignores admissibility against the protected marks during maximization. Apply U_0 to p=13 and U_1 to p=17 by the same argument. An omitted anchor can be assigned an arbitrary mark-avoiding residue; each anchor is larger than the number of marks. This only adds coverage. Consequently the certificate is

    coverage ≤ U_0(ceil(X/13)) + U_1(ceil(X/17))
                + Σ_(17<p≤B) U_2(ceil(X/p)).

The one-anchor version replaces the p>13 term by U_1. This differs from subtracting unconditional minimum overlaps from independent maxima: it never takes the phase maximizing a class and that minimizing its overlap from separate charts.

| Last prime | One anchor bound | Two anchor bound |
|---:|---:|---:|
| 1669 | 19033 | 18481 |
| 1759 | 19187 | 18635 |
| 1777 | 19201 | 18649 |
| 2089 | 19719 | 19167 |
| 2099 | 19731 | 19179 |
| 2111 | 19743 | 19191 |

The previous prime before 2111 is 2099; 19179<19190 excludes that entire bank. The one-anchor version alone gives 1777. Phases for distinct later primes are still deliberately relaxed; no claim of exactness at 2111.

## Deterministic replay

```js
const R=2310, X=92400, gcd=(a,b)=>b?gcd(b,a%b):a;
const A=Array.from({length:R+Math.ceil(X/13)+1},(_,h)=>+(gcd(h,R)===1));
const P={};
for(const m of [1,13,17,221]){
  P[m]=Array.from({length:m},()=>[0]);
  A.forEach((v,h)=>{const q=P[m][h%m];q.push(q.at(-1)+v);});
}
function cnt(s,e,m,a){
  const q=P[m][a];
  return q[Math.ceil((e-a)/m)]-q[Math.ceil((s-a)/m)];
}
const memo=new Map();
function cap(L,k){
  const key=3*L+k;
  if(memo.has(key))return memo.get(key);
  let best=0;
  for(let s=0;s<R;s++){
    const e=s+L, b=cnt(s,e,1,0);
    if(b<=best)continue;
    if(!k){best=b;continue;}
    for(let a=0;a<13;a++){
      const c=b-cnt(s,e,13,a);
      if(c<=best)continue;
      if(k===1){best=c;continue;}
      for(let t=0;t<17;t++){
        const crt=a+13*((4*(t-a)%17+17)%17);
        best=Math.max(best,c-cnt(s,e,17,t)+cnt(s,e,221,crt));
      }
    }
  }
  memo.set(key,best);return best;
}
let v=0,w=0,last=0;
for(let p=13;p<=2111;p++){
  let prime=true;
  for(let q=2;q*q<=p;q++)if(p%q===0){prime=false;break;}
  if(!prime)continue;
  const L=Math.ceil(X/p);
  v+=cap(L,p===13?0:1);
  w+=cap(L,p===13?0:p===17?1:2);
  if(p===2099 && (v!==19731||w!==19179))throw Error("2099");
  if(p===2111 && (last!==2099||v!==19743||w!==19191))throw Error("2111");
  last=p;
}
```
