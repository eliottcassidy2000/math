# Source status and exact deletion slack of the 19-runner prime ledger

The [public prior-work correction](https://github.com/munimtechnologies/lonely-runner-16/blob/main/CORRECTION.md) traces a computer-assisted 16-runner claim to [Allikvere's October deposit](https://doi.org/10.5281/zenodo.23304361), with product logarithm below 459.084 and 59 prime certificates according to the correction, and the conditional 17-runner claim to [Toner's deposit](https://doi.org/10.5281/zenodo.23552885). Allikvere's [arXiv article](https://arxiv.org/abs/2609.02604) covers 14 and 15 in version two, not 16. This note did not replay the 16-runner deposit.

[Silver's December 19-runner release](https://github.com/silverdavi/lonely-runner/releases/tag/k18-v1.0.0) reports 102 gates. It distinguishes unconditional kernel lemmas and the arithmetic ledger from the final Lean implication, which takes the induction input, product bound and per-prime certificates as explicit parameters. Its release notes describe a standing computational hypothesis for some sharded lists and independent sample checks. This source audit does not verify the retained gate certificates or those outside inputs.

## Fifty choices of one gate to omit, no choice of two

Let D=lcm(2,…,19)=232792560 and take the 102 listed primes. Retaining the 609.3 log cap and every other input, the *numeric contradiction* still works after omitting one listed gate iff its prime is at most 397. There are exactly 50 such choices, including 31. The first non-omittable prime is 401. No pair can be omitted: dropping the two smallest primes, 31 and 37, already places the product below the bound. The arithmetic ledger admits a 101-gate sublist but no 100-gate sublist from those same primes. This does not determine whether 31 can be omitted in the independent 16-runner approach.

Replay uses product^10 compared with e^6093. Bound e by the factorial sum through 20! and a tail less than 1/(20·20!), then compare with the indicated rational powers using integers. The final log in the printout is display only.

```js
console.log((()=>{

const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(d=>n%d!==0), gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=[31,37,53,71,73,...Array.from({length:607},(_,i)=>127+i).filter(p=>prime(p)&&![139,229,233].includes(p))];
const D=Array.from({length:18},(_,i)=>BigInt(i+2)).reduce((a,b)=>a/gcd(a,b)*b,1n);
const P=Q.reduce((a,b)=>a*BigInt(b),D);
const den=10n**15n, lo=2718281828459045n, hi=lo+1n;
let fact=1n,num=1n;
for(let i=1n;i<=20n;i++){fact*=i;num=num*i+1n;}
if(!(num*den>lo*fact&&(num*420n+21n)*den<hi*fact*420n))throw Error('e bound');
const lowPower=lo**6093n, hiPower=hi**6093n, denPower=den**6093n;
const check=x=>{const M=x**10n*denPower;return M>hiPower?1:M<lowPower?-1:0;};
const ok=Q.filter(p=>check(P/BigInt(p))===1);
if(Q.length!==102||D!==232792560n||check(P)!==1||check(P/(31n*37n))!==-1)throw Error('ledger');
if(Q.some(p=>!check(P/BigInt(p))))throw Error('one-deletion ambiguity');
return {count:Q.length,ok:ok.length,last:ok.at(-1),first:Q.find(p=>!ok.includes(p)),ln:Math.log(Number(D))+Q.reduce((a,b)=>a+Math.log(b),0)};

})());
```
