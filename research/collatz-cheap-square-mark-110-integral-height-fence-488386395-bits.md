# Exponent 110 needs a start above two to the 488386395

The [110-halving local certificate](https://github.com/eliottcassidy2000/math/blob/271f6e214608d0b219ef00d676bc4df6a377d7c4/research/collatz-cheap-square-mark-110-passes-every-finite-modulus.md) and its [eight-rail height test](https://github.com/eliottcassidy2000/math/blob/0626bc6929617b40b6e33cfae06b48774c821b9d/research/collatz-cheap-square-mark-110-eight-rails-height-fence.md) leave the integral word (2,1,2,3,110) open. An exact continued-fraction scan proves that **any actual pair of square marks on this word requires a starting integer x>2^488386395**, i.e. at least 147,018,955 decimal digits. This bound concerns the named square marks, not an entire cycle or unrestricted descent.

## Necessary norm

Let T=2^110 and let the positive roots of the first and fifth sums be t,u. With the marked constants from the linked exact cylinder, t is even, and the second sum is 0 or 2 mod 4, so if square then u is even. The second sum is always 0 mod 9, so u is divisible by 6. Hence X=2^58 u/6 and Y=9t/6 are integers. The exact elimination is
```
X²−dY²=N
d=(T+3)/7=185439173519100986733232011757861
N=(47T+253)/63=968404572821971819606878283624387
  =715778777531 · 1352938370375238919577.
```
The norm bound does not need the extra cycle pin 9|Y. Each displayed factor of N is prime (deterministic certificate below), so a positive solution is primitive and Y is invertible modulo N. Set r=XY^(-1) mod N, p=(X−rY)/N. The fraction p/Y is reduced and differs from (√d−r)/N by 1/[Y(X+√d Y)]<1/(2Y²). It is therefore a convergent. As in the [exponent-38 norm calculation](https://github.com/eliottcassidy2000/math/blob/da6717319071a8810e8f584bd1a490020e7f83de/research/collatz-square-mark-exponent-38-all-marked-pell-orbits.md), comparing the √d coefficients in the continued-fraction identity shows that a norm-N solution requires a complete quotient denominator of absolute value 1.

## Scan and bit bound

All four starting roots are in the first replay block. Through complete-quotient index 144,000,000 none hits a denominator ±1. The last three columns below are the integer state and an exponent B certifying that the corresponding denominator of the convergent is ≥2^B:
```
root order  P                   Q                   B
0           10635119256059401   17690359434972020    244197266
1           10659457027111085    4258721352347667    244218100
2           13603584059590981   11229922541469957    244193199
3           13133262449220919     972645831401235    244210150
```
To keep the certificate small, split the later partial quotients into blocks and accumulate the floor of log₂ of each block's continuant. Concatenation gives at least the product of the block continuants because all coefficients are nonnegative; no huge integer denominator need be written out. Thus Y≥2^244193199 if a norm solution exists. The first square mark t²=(7x+1)/4 gives x=(16Y²/9−1)/7>Y²/5>2^488386395.

This is a finite height exclusion, not an exhaustive scan of the full reduced period. To resolve existence, the next test is a principal-ideal computation in the real quadratic order followed by the marked congruences on its unit orbit.

## Initial roots, primality and first 144 steps (JavaScript)

```js
const T=1n<<110n,d=(T+3n)/7n,N=(47n*T+253n)/63n,s=13617605278429133n;
const p=715778777531n,q=1352938370375238919577n, ps=[2n,47n,25243n,16111n,8847624937n];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function smallPrime(n){if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;}
function pow(a,n,m){let x=1n;while(n){if(n&1n)x=x*a%m;a=a*a%m;n>>=1n;}return x}
if(p*q!==N||p===q||!smallPrime(p)||!ps.every(smallPrime)||2n**3n*ps.slice(1).reduce((a,b)=>a*b,1n)!==q-1n||pow(3n,q-1n,q)!==1n||ps.some(v=>gcd(pow(3n,(q-1n)/v,q)-1n,q)!==1n))throw Error("factor certificate");
if(s*s>=d||(s+1n)**2n<=d)throw Error("sqrt");
const R=[116087327805034338618766548875574n,132260015457299094643484869563620n,836144557364672724963393414060767n,852317245016937480988111734748813n];
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
for(const r of R){if((r*r-d)%N!==0n)throw Error("quadratic root");
 let P=-r,Q=N;for(let i=1;i<=144;i++){
  let a=Q>0n?fl(s+P,Q):fl(-s-1n-P,-Q);P=a*Q-P;
  const z=d-P*P;if(z%Q)throw Error("integral quotient");Q=z/Q;
  if(Q===0n||Q===1n||Q===-1n)throw Error("early hit");
 }
 console.log(String(P),String(Q));
}

```

## Remaining exact quotient scan and continuant bound (C, GCC)

```c
#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
typedef __int128 I;
static const int64_t S=13617605278429133LL;
int main(void){
  I d=((I)1<<110)+3; d/=7;
  int64_t starts[][2]={{3662324529064065LL,12636895048652731LL},{13268478232539516LL,931759615992115LL},{448795485250715LL,13431741223136316LL},{13148848985915787LL,563078788183213LL}};
  for(int k=0;k<4;k++){
    int64_t p=starts[k][0],q=starts[k][1],lo=q; uint64_t bits=0, A=1, B=0;
    for(uint64_t i=145;i<=144000000ULL;i++){
      int64_t a=(S+p)/q; p=a*q-p;
      q=(int64_t)((d-(I)p*p)/q);
      I C=(I)a*A+B; if(C>=((I)1<<60)){uint64_t hi=(uint64_t)(C>>64);bits+=hi?(127-__builtin_clzll(hi)):(63-__builtin_clzll((uint64_t)C));A=1;B=0;}else{B=A;A=(uint64_t)C;}
      if(q<=0 || p<0 || p>S || q>2*S) return 2;
      if(q<lo)lo=q;
      if(q==1){printf("hit %d %" PRIu64 "\n",k,i);return 3;}
    }
    printf("%d %" PRId64 " %" PRId64 " %" PRId64 " %" PRIu64 "\n",k,p,q,lo,bits+(63-__builtin_clzll(A)));
    fflush(stdout);
  }
}

```
