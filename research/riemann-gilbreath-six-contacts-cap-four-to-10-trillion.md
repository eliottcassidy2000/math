# Six contacts with gap at most eight: no consecutive block through 10^13

The [cap-four classification](https://github.com/eliottcassidy2000/math/blob/32265c1f07698d9aec26bc3e3d7dc81caa1b33e8/research/gilbreath-cap-four-prime-right-edge-five-contacts.md) leaves exactly three half-gap templates for six contacts (first-hit optimal bank followed by ten unit drivers). I checked their starting values through 10^13. Above 251 no template even has all fourteen marked positions prime. Below 252 there are three marked-prime hits, all with interlopers.

| Half-gap template | Residues mod 29# | Starts after 29# sieve | After primes 31–251 | All marked prime above 251 |
|:---|---:|---:|---:|---:|
| 2343212343213 | 15,120 | 23,370,497 | 20,346 | 0 |
| 2123432343213 | 18,144 | 28,044,594 | 24,509 | 0 |
| 1234321234324 | 18,144 | 28,044,597 | 24,330 | 0 |

The small starts are respectively 13,13,11. Their extra interior primes are {19,29,59}, {31,41,59}, and {19,29,59,73}. Once genuine consecutiveness is imposed, five is the exact achieved maximum for starting primes at most 10^13, via the earlier five-contact witness at 391,498,504,343. This is not an all-height exclusion.

## Replay

Simple CRT enumeration uses Number only for integers below 2^53. The marked-prime rejection uses BigInt strong probable-prime tests: a failed test proves compositeness. No candidate passed all tests, so neither a deterministic bound for the base list nor accepting a probable prime is needed. The small cases use exact trial division.

```js
const B=10_000_000_000_000, words=["2343212343213","2123432343213","1234321234324"];
const ps=[]; for(let p=2;p<=251;p++) if(ps.every(q=>p%q)) ps.push(p);
function survives(n) {
 let N=BigInt(n), d=N-1n, s=0;
 while (!(d&1n)){d>>=1n;s++;}
 bases: for(const base of [2n,3n,5n,7n,11n,13n,17n]) {
   let y=base,x=1n,k=d;
   while(k){if(k&1n)x=x*y%N;y=y*y%N;k>>=1n;}
   if(x===1n||x===N-1n)continue;
   for(let i=1;i<s;i++){x=x*x%N;if(x===N-1n)continue bases;}
   return false;
 }
 return true;
}
function smallPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const w of words) {
 const O=[0];for(const d of w)O.push(O.at(-1)+2*Number(d));
 const fs=ps.map(p=>{const f=new Uint8Array(p);for(const o of O)f[(p-o%p)%p]=1;return f;});
 let M=1,R=[0],j=0;
 for(;ps[j]<=29;j++){
   const p=ps[j],f=fs[j],X=[];
   for(const r of R)for(let i=0,x=r;i<p;i++,x+=M)if(!f[x%p])X.push(x);
   M*=p;R=X;
 }
 let tried=0, screened=0, retained=0;
 for(let a=0;a<=B;a+=M)for(const r of R){
    const x=a+r;if(x<=251||x>B)continue;
    tried++;
    let ok=true;for(let i=j;i<ps.length;i++)if(fs[i][x%ps[i]]){ok=false;break;}
    if(!ok)continue;
    screened++;if(O.every(d=>survives(x+d)))retained++;
 }
 const small=[];for(let x=2;x<=251;x++)if(O.every(d=>smallPrime(x+d))){
   const extra=[];for(let d=1;d<O.at(-1);d++)if(!O.includes(d)&&smallPrime(x+d))extra.push(x+d);
   small.push([x,extra]);
 }
 console.log(w,M,R.length,tried,screened,retained,small);
}
```

The [finite cyclic-gap wheel](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md) provides the local sieve, the [cap-three edge census](https://github.com/eliottcassidy2000/math/blob/d89275140be8120ac0490428695fcbe15b5b2113/research/heraclitus-gilbreath-cap-three-prime-right-edge-first-zero-ceiling.md) provides the lower-rung comparison, and the [pinned-prefix positive cutoff](https://github.com/eliottcassidy2000/math/blob/7f7fb12cea12c08dcb6ee5487644bfce72ee4627/research/riemann-gilbreath-consecutive-prime-positive-collar-cutoff.md) is a separate global-in-height restriction on a different sign chamber. This scan does not address the prime-2 wall.
