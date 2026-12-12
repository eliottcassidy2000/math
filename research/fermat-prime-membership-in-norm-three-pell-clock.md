# Fermat primes fit the norm-three Pell clock, but one F5 factor does not

The [norm-three threshold classification](https://github.com/eliottcassidy2000/math/commit/7af74d32302ca8b870a1d286e059cf8dbc70f9c1) gives candidate flip products \(M=f_{3m}/2\) with odd m, where \(f_n\) is Fibonacci; actual comparison products must be squarefree. This note separates **membership as a prime factor of such a denominator** from the much stronger requirement that the whole denominator be squarefree. Write \(\mathcal F_j=2^{2^j}+1\) for a Fermat number.

For a prime \(p\equiv1\bmod4\), it can appear in a norm-three Pell denominator before the squarefree filter exactly when its Fibonacci rank \(r_p=\min\{n>0:p\mid f_n\}\) is odd. This always holds for \(p=5\) and for inert primes \((5/p)=-1\). For split \(p\ne5\), it holds exactly when the 2-primary part of the multiplicative order of \(\varphi=(1+\sqrt5)/2\) modulo p is 4. Consequently **every prime Fermat number from 5 onward** can occur in an unfiltered norm-three denominator. In contrast, 641, a factor of the known composite \(\mathcal F_5\), has rank 320 and can never occur there; the other factor \(6{,}700{,}417\) has odd rank \(3{,}350{,}209\) and can.

## The golden ratio and degree-two Frobenius give the parity criterion

For \(p\ne5\), work in a splitting field of \(X^2-X-1\) over \(\mathbb F_p\). Its roots \(\varphi,\psi\) have product \(-1\), and Binet's formula gives
\[
 r_p=\operatorname{ord}(\varphi/\psi)=\operatorname{ord}(-\varphi^2).
\]
Indeed the denominator \(\varphi-\psi\) is a unit. Thus \(p\mid f_n\) precisely when \(r_p\mid n\). An odd index of the required form \(3m\) exists exactly for odd \(r_p\); its least possible value is \(\operatorname{lcm}(3,r_p)\).

In the inert case Frobenius interchanges the roots, so \(\varphi^{p+1}=-1\). Since \(p\equiv1\bmod4\),
\[
 (-\varphi^2)^{(p+1)/2}=(-1)^{(p+1)/2}\varphi^{p+1}=1
\]
and \((p+1)/2\) is odd. In the split case write \(p-1=2^s u\) with u odd. The condition is \((-\varphi^2)^u=1\), exactly \(\varphi^{2u}=-1\), which says the 2-primary order of \(\varphi\) is four. This is independent of which golden root is chosen. At p=5 the rank is 5 directly. Every Fermat prime \(\mathcal F_j\) with \(j\ge2\) is \(2\bmod5\) and \(1\bmod4\), so falls into the inert branch. This is conditional on primality and provides no test for a further Fermat prime.

## The earliest common denominator of the four known permitted Fermat primes

The exact ranks and first lifted values are:
| \(p\) | \(r_p\) | \(f_{r_p}\bmod p^2\) |
|---:|---:|---:|
| 5 | 5 | 5 |
| 17 | 9 | 34 |
| 257 | 129 | 4,112 |
| 65,537 | 3,641 | 903,493,082 |
| 641 | 320 | 245,503 |
| 6,700,417 | 3,350,209 | 36,569,837,421,365 |

Their least common permitted index for **5,17,257,65537** is \(L=7{,}045{,}335\), so \(m=L/3=2{,}348{,}445\). In \(f_{Lk}/2\) for k odd, these four particular primes each occur to exponent one exactly when \(\gcd(k,5\cdot17\cdot257\cdot65537)=1\). For \(p\ne5\), use the valuation identity \(v_p(f_n)=v_p(f_{r_p})+v_p(n/r_p)\) when \(r_p\mid n\); it follows by applying the odd-prime lifting identity to the ratio of Binet roots in the unramified p-adic splitting field. For 5 the identity is \(v_5(f_n)=v_5(n)\): the root ratio starts \(1\bmod\sqrt5\), and a binomial expansion raises its valuation by exactly one under fifth powering, starting at \(v_5(\varphi/\psi-1)=1/2\). These are the standard [Fibonacci valuation laws](https://www.mathstat.dal.ca/FQ/Scanned/33-3/lengyel.pdf).

The actual simultaneous **squarefree** question reduces to the one integer \(f_L/2\): it divides every eligible \(f_{Lk}/2\) by Fibonacci divisibility. If it is squarefree it is itself an eligible denominator, and if it is not, no larger one works. Since \(L\equiv3\bmod6\), the Fibonacci recurrence modulo four gives \(f_L=2\bmod4\). For prime divisors of L the replay finds only 5 can divide \(f_L\), and it occurs once. Hence any squared odd prime in \(f_L/2\) would have to be a Fibonacci–Wieferich prime (its square already divides its own rank term), not an extra factor introduced by the index. The bounded replay excludes primes up to 300,000, but leaves the squarefree question open.

## Exact arithmetic replay

```js
const fib=(n,p)=>{let a=0n,b=1n;
 for(const bit of n.toString(2)){
  const c=a*((2n*b-a+p)%p)%p,d=(a*a+b*b)%p;
  if(bit==="0"){a=c;b=d;}else{a=d;b=(c+d)%p;}
 }return a;
};
function fac(x){const a=[];for(let p=2n;p*p<=x;p++)if(x%p===0n){a.push(p);while(x%p===0n)x/=p;}if(x>1n)a.push(x);return a;}
const cases=[[5n,5n,5n],[17n,9n,34n],[257n,129n,4112n],[65537n,3641n,903493082n],[641n,320n,245503n],[6700417n,3350209n,36569837421365n]];
for(const [p,r,x] of cases){
 if(fac(p)[0]!==p||fib(r,p*p)!==x||x%p||x===0n||fac(r).some(t=>fib(r/t,p)===0n))throw Error("rank or valuation");
}
const L=7045335n;
if(String(fac(L))!=="3,5,11,43,331"||cases.slice(0,4).some(([p])=>fib(L,p*p)%p||fib(L,p*p)===0n)||[3n,11n,43n,331n].some(p=>fib(L,p)===0n))throw Error("joint index");
const max=300000,S=new Uint8Array(max+1);let checked=0;
for(let p=2;p<=max;p++)if(!S[p]){
 for(let q=p*p;q<=max;q+=p)S[q]=1;
 if(p>2){const z=BigInt(p);if(fib(L,z*z)===0n)throw Error("small square");checked++;}
}
return {ranks:cases.length,L:String(L),checked};
```

Archive cues: [the two-flip Gaussian height grid](https://github.com/eliottcassidy2000/math/commit/35f263d7f94c6185750ea71f6c5e7b2bc94ac056) suggested keeping the up-to-sign denominator separate from its all-prime admissibility; [the unweighted Fermat quotient](https://github.com/eliottcassidy2000/math/commit/f25e8737588a2abd4606b8f3fda73cbbe944d0ba) suggested comparing the two factors of \(\mathcal F_5\) even when the scalar clock is shared; [the cyclic field pivot](https://github.com/eliottcassidy2000/math/commit/e19ba5cc9a921ebcdf0987e786741125c4896200) suggested checking actual Frobenius orders rather than just the presence of an arithmetic symbol. These are distinct finite arithmetic clocks, not an identification of the tournament and arithmetic Frobenius.
