# Least sum of primes and smallest prime cutoff can disagree by one

For the [ternary Pell-square verifier](https://github.com/eliottcassidy2000/math/blob/ed44387f6ceb011fb37264bb9390a7143ad1fd42/research/hardy-collatz-ternary-prime-cutoffs-depth14-through33.md), replacing the largest-prime objective by the sum of the distinct rational primes gives a different optimum. At depth 21 with two bad reports, the best total is **3033502428873**. Among banks that attain the smallest possible largest prime, the best total is **3033502428874**, exactly one higher. The two objectives are not two formulations of the same optimization. Here sum-of-primes is a specified mathematical cost, not an estimate of actual runtime.

## Two choices suffice in a certified range

Call a row strong when its square period is divisible by 3^a, and clean if it is strong but cannot reflect on e≡1 mod 3. Assume in the competitive range that all lane-visible reflecting strong centers are distinct mod 3^a, and each may be realized with an even exponent difference (odd period or even center). Then a bank has exact cross-address distance s if its s strong rows are clean, and s−1 if it includes a reflecting strong row. In either case weak rows cannot improve this worst case: choose a difference divisible by all their periods and having valuation a−1 at 3. If there is a reflecting strong row, also choose the exponent sum at that row's center. The even compatibility hypothesis ensures this is possible. Conversely two reflected strong rows cannot both hide that pair, by the distinct centers. This uses the same linked witness as the [depth-14 double-reflection search](https://github.com/eliottcassidy2000/math/blob/1234082ec4c92e8849694f6fa4145ddc50de7312/research/collatz-ternary-depth14-first-double-reflection-and-fast-deep-census.md).

For required distance D=2t+b+1 (t wrong, b erased), an optimal bank chooses between the D cheapest clean rows and the D+1 cheapest strong rows. Both constructions work. Every successful bank containing a reflector needs at least D+1 strong rows, so charging only its strong rows proves the lower bound. The rule works for any increasing additive row costs, and for a fixed largest-prime cap discard choices that exceed it. For a global sum optimum it is enough to certify the hypotheses through the smaller candidate sum: any prime beyond that alone costs more.

## Exact examples

| Depth | Bad reports | Least global sum | Least sum at smallest feasible prime cap | These two banks' largest primes |
|---:|---:|---:|---:|---|
| 15 | 3 | 12253966583 | 13258390072 | 2955874843 vs 2955874841 |
| 16 | 3 | 45199057047 | 45199057048 | 10847773691 vs 10675586809 |
| 21 | 2 | 3033502428873 | 3033502428874 | 1150638852331 vs 836828256241 |
| 23 | 1 | 19958353911325 | 20146640268976 | 9790890598009 vs 7908027021467 |

Depth 21's five clean rows are 251048476873, 313810596089, 585779779369, 732224724211, 1150638852331. At the smallest feasible cutoff the only needed strong bank is the first six strong rows, 251048476873, 313810596089, 313810596091, 585779779369, 732224724211, 836828256241. In both depth-16 and depth-21 examples the difference of one is an equality of the fully checked integer price, not numerical rounding.

This is the [coherence versus cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinction between keeping all shared addresses feasible and choosing what to pay for. It concerns exact square reports with whole-report faults, not the Collatz join horizon.

## Replay

The trit projection and deterministic 64-bit primality test are from the linked deep-clock calculation, with the range guard included. For each example the 100th strong prime exceeds the candidate bound, and all smaller strong rows are checked.

```js

function isP(n){
 if(n>=(1n<<64n))throw Error('range');if(n<2n)return false;
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false;}
 const pow=(a,e)=>{let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r;};let v=n-1n,s=0;while(!(v&1n)){v>>=1n;s++;}
 for(const a0 of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){const a=a0%n;if(!a)continue;let z=pow(a,v);if(z===1n||z===n-1n)continue;let k=1;for(;k<s;k++){z=z*z%n;if(z===n-1n)break;}if(k===s)return false;}return true;
}
function probe(P,sign,m,k){
 const mod=x=>(x%P+P)%P;
 const mul=([x,y],[a,b])=>[mod(x*a+6n*y*b),mod(x*b+y*a)];
 const pow=(x,n)=>{let y=[1n,0n];for(;n;n>>=1n,x=mul(x,x))if(n&1n)y=mul(y,x);return y;};
 const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],one=[1n,0n],V=[49n,20n];
 if(pow([6n,0n],(P-1n)/2n)[0] !== (sign>0?1n:P-1n))return;
 let d=(P-BigInt(sign))/2n, fac=[3n], j=BigInt(k);for(let q=2n;q*q<=j;q++)if(j%q===0n){fac.push(q);while(j%q===0n)j/=q;}if(j>1n)fac.push(j);
 for(const q of fac)while(d%q===0n&&eq(pow(V,d/q),one))d/=q;
 if(d%m)return;
 const R=[mod(73n*pow([25n,0n],P-2n)[0]),mod(-28n*pow([25n,0n],P-2n)[0])];
 if(!eq(pow(R,d),one))return [P,d,null,null];
 const g=pow(V,d/m),r=pow(R,d/m),omega=pow(g,m/3n),omega2=mul(omega,omega);
 let c=0n,f=1n;
 for(let e=m/3n;e;e/=3n,f*=3n){
  const z=pow(mul(r,pow(g,(m-c)%m)),e);
  c+=f*(eq(z,one)?0n:eq(z,omega)?1n:eq(z,omega2)?2n:(()=>{throw Error("log")})());
 }
 const even=d%2n===1n||eq(pow(R,d/2n),one);
 return [P,d,c,even];
}
function take(a,N){const m=3n**BigInt(a),rows=[];
 for(let k=1;k<=20000;k++)for(const s of [-1,1]){
  const p=2n*m*BigInt(k)+BigInt(s);if(p>=(1n<<64n))return rows;if(!isP(p))continue;
  const row=probe(p,s,m,k);if(row)rows.push(row);if(rows.length===N)return rows;
 }throw Error("too few");
}

for(const [a,t,want] of [[15,3,12253966583n],[16,3,45199057047n],
                         [21,2,3033502428873n],[23,1,19958353911325n]]){
 const R=take(a,100),clean=r=>r[2]===null||r[2]%3n!==2n;
 const D=2*t+1,X=R.filter(clean).slice(0,D),Y=R.slice(0,D+1),
       sum=x=>x.reduce((z,r)=>z+r[0],0n);
 const C=sum(X),ref=R.filter(r=>r[0]<=C&&!clean(r));
 if(R.at(-1)[0]<=C||C!==want||sum(Y)<=C||X.at(-1)[0]<=Y.at(-1)[0]
    ||new Set(ref.map(r=>r[2])).size!==ref.length||ref.some(r=>!r[3]))
   throw Error("certificate "+a);
 console.log(a,C.toString(),sum(Y).toString(),X.at(-1)[0].toString(),Y.at(-1)[0].toString());
}
```
