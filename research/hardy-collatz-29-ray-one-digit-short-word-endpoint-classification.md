# A single actual rival digit decides almost all shorter endpoint screens

On the marked 29-step ray write its square rival root as z=5r. Its equation is 2^27 u=243z²+693, and [the actual rival register](https://github.com/eliottcassidy2000/math/blob/6d91ce029b4b0b3763c41bb25997a17d27f161b6/research/collatz-twenty-odd-exact-five-adic-rival-register-and-odd-clock-overlap.md) attains every 5-adic digit of r. Substitute this equation into each of the 124 shorter words in the [complete endpoint sieve](https://github.com/eliottcassidy2000/math/blob/6c212b57cfe0f459f5b353519df6b61d4c9fa11a/research/ramanujan-collatz-twenty-odd-complete-five-adic-endpoint-screen.md). If the shifted endpoint is (A u+C)/Q, the unshifted endpoint becomes
```
 (a+25 b r²)/d,  a=693A+2^27(C−Q), b=243A, d=2^27 Q.
```

**On the actual ray only five shorter words have phase-sensitive 5-adic square tests.** In order r=0,1,2,3,4 mod 5, the exact table is:

```
+++++     58
-----     61
--++-      2
++--+      2
-+??+      1
```

Here + means square throughout, − nonsquare throughout, and ? genuinely varies with higher digits. The unique varying word is `O E O^19 E O E O`. For it r=2 or 3 mod 5 gives a simple zero after extracting the common factor 25, so the endpoint is 5³ times a Haar-uniform 5-adic integer there. It is square with probability **1/12** on each of these two classes. All other classes and words can skip the higher-digit read. These are square tests in Z_5, not integer endpoint or descent claims.

Proof: a has valuation 0,1,2 on the 124 entries, in counts 101,18,5. The first two cases are constant, since the second term is divisible by 25. In the last case divide by 25. If the reduced unit vanishes at a phase, that phase is nonzero and has derivative 2br/d a unit, hence gives the full 5Z_5 disk locally. Otherwise the Legendre test on the nonzero residue decides it. The [8191 raw trace](https://github.com/eliottcassidy2000/math/blob/6e64746689d496cedfc799f8431ed6eb0c0cf6b7/research/hardy-collatz-8191-reads-next-five-adic-pell-digit.md) distinguishes the three square-classes of r mod 5 because the rival and chord equations jointly determine r² from c/5 mod 25 on these five phases.

```js
const U=2n**20n,gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,p)=>(a%p+p)%p;
function val(a){if(!a)return 99;let v=0;while(a%5n===0n){a/=5n;v++;}return v;}
const hist={},counts={},special=[];
function walk(A,C,Q,h,b,w){
 if(C%gcd(A,Q))return;
 if(b&&(A<U*Q||A+C<U*Q)){
  const a=693n*A+2n**27n*(C-Q),B=243n*A,d=2n**27n*Q,k=val(a);
  if(k>2)throw Error("valuation");
  hist[k]=(hist[k]??0)+1;let s="";
  for(let r=0n;r<5n;r++){
   const f=a+25n*B*r*r,j=val(f);
   if(j>=3){if(r===0n)throw Error("derivative");s+="?";}
   else{const t=mod(f/5n**BigInt(j),5n),q=mod(d,5n);s+=j%2===0&&(t===q||t===5n-q)?"+":"-";}
  }
  counts[s]=(counts[s]??0)+1;if(s.includes("?"))special.push(w);
 }
 if(h===26)return;
 walk(2n*A,2n*C,3n*Q,h+1,b,w+"O");
 if(b<3)walk(2n*A,2n*C-Q,Q,h+1,b+1,w+"E");
}
walk(3n**19n,0n,1n,0,0,"OE");
if(Object.values(hist).join()!=="101,18,5" ||
 ["+++++","-----","--++-","++--+","-+??+"].map(k=>counts[k]).join()!=="58,61,2,2,1" ||
 special.join()!=="OE"+"O".repeat(19)+"EOEO")throw Error("classification");
```
