# Exact 144 / 1440 first-hit wall on the 0110 twin reflection

The [earlier 144/1440 chart](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md) gives an upper bound on the surviving residue fraction. This note identifies every surviving residue, exactly, on the same even arm. It keeps the [marked-band principle](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md): compare at each named prefix, not just at the end.

Put A(s)=61118+531441s and m(s)=25339+196608s for integers s≥0, after the preceding elimination t=8s. Let T be the shortcut map and let o(j) count odd moves among the first j from A(s). The numerical first strict crossing below m(s), if it occurs through step 1440, is at exactly the first address j with

    531441·3^o(j) < 196608·2^j.

If the wall records no crossing through 1440, neither does the numerical orbit. This is not a statement about the other arm or about later steps.

## Exact verification of the two signs

For each j let b_j be the least nonnegative integer b such that the displayed strict inequality fails for o=b. For s≥318, each permitted prefix is certified by the lower bound T^j(A) ≥ A·3^o/2^j. In fact, an exact comparison verifies A(318)·3^b ≥ m(318)·2^j for every j through 1440. The ratio A(s)/m(s) increases, so the same test works for larger s. At j=1038 this lower-bound test fails for s=317 and passes at 318; this sharpness concerns only the sufficient lower-bound test.

At a first forbidden prefix, if no numerical crossing preceded it, every pre-step value is at least m(s). Each odd multiplier is at most (3+1/m(s))/2 and each even multiplier is 1/2. At o=b−1, an exact integer comparison for every j with b≥1 verifies

    531441·(3m(318)+1)^(b−1) < 196608·2^j·m(318)^(b−1).

This proves the upper bound is strictly below m(s), and remains true at larger s and smaller o. The small starts 0≤s<318 are checked with the true map; both walls give the same first hit for each, with the latest at step 97 for s=113.

## Exact residue fractions

The parity-word map for the shortcut iteration is a bijection on residues modulo 2^j (each extra starting digit chooses the next parity). It applies here because A has odd slope. Pascal recursion, discarding counts below b_j at every step, therefore gives the **exact** survivor count. Divide by 2^(j+3) to include the initial t=8s cut.

| Steps j | b_j | Exact survivor density, rounded |
|---:|---:|---:|
| 144 | 90 | 2.03564 × 10^−5 |
| 1440 | 908 | 2.33159 × 10^−26 |

For any two starting parameters congruent mod 2^1440, the entire first-hit answer through 1440 is now the same, regardless of their mod-5 registers. Thus adding the 5 register from the 144→1440 report cannot improve this answer once the determining parity prefix has been read. This is an exact finite result, not a claim of independence or convergence.

## Integer replay

```js
const m=s=>25339n+196608n*s, A=s=>61118n+531441n*s;
const check=(x,msg)=>{if(!x)throw Error(msg)};
const bt=[0];let den=1n,p=1n,b=0,dp=[1n];
for(let j=1;j<=1440;j++){
 den*=2n;
 while(531441n*p<196608n*den){p*=3n;b++}
 bt[j]=b;
 check(A(318n)*p>=m(318n)*den,'lower '+j);
 if(j===1038)check(A(317n)*p<m(317n)*den,'sharp lower');
 if(b){const e=BigInt(b-1),M=m(318n);
 check(531441n*(3n*M+1n)**e<196608n*den*M**e,'upper '+j)}
 const next=Array(j+1).fill(0n);
 for(let k=b;k<=j;k++)next[k]=(dp[k]??0n)+(dp[k-1]??0n);
 dp=next;
 if(j===144||j===1440)console.log(j,String(dp.reduce((x,y)=>x+y,0n)),String(2n**BigInt(j+3)));
}
let latest=0,site=null;
for(let s=0n;s<318n;s++){
 let a=A(s),u=0,v=0,k=0;
 for(let j=1;j<=1440;j++){
 if(a%2n){a=(3n*a+1n)/2n;k++}else a/=2n;
 if(!u&&a<m(s))u=j;if(!v&&k<bt[j])v=j;
 if(u&&v)break;
 }
 check(u===v&&u>0,'exception '+s);
 if(u>latest){latest=u;site=s}
}
check(latest===97&&site===113n,'last exception');
```
