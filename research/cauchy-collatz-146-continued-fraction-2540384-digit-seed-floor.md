# The 146-halving word has a 2,540,384-digit lower bound on its start

December 18, 2026. For the four named ideal targets in [Littlewood's 146 norm reduction](https://github.com/eliottcassidy2000/math/blob/041002b7592c75a82eed51fac0e345edf0238c43/research/littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md), scan both orientations using ordinary continued fractions of the conjugate embedding. There is no generator of positive norm at any of the first 2,500,000 convergents on each of the eight reads. A rigorously accumulated denominator floor implies that any actual marked starting value has at least 2,540,384 decimal digits. This does **not** decide principality, unit phases, or existence above that floor.

## Why this is a height exclusion and not just a search timeout

Put D=(2^146+3)/7 and N=(47D+16)/9, with the certified squarefree D,N from the target note. A positive norm solution satisfies X²−DY²=N; change signs if necessary to assume X,Y>0, noting that X=0 is impossible and Y=0 would make squarefree N>1 a square. For one of the eight signed roots choose its odd representative P modulo N so that X−PY≡0 mod N. Write beta = X+Y√D. With alpha=(P−√D)/(2N) and c=(X−PY)/N, the exact identity is
    c+2Y alpha = beta'/N = 1/beta.
The rational −c/(2Y) is reduced: any common divisor would make beta divisible by that integer in the maximal order, forcing its square to divide N. Since beta>2√D Y>4Y, the rational satisfies Legendre's ordinary continued-fraction criterion for alpha.

Write the n-th complete quotient of alpha as (P_n+√D)/Q_n, starting at (−P,−2N), and the n-th convergent as u_n/v_n. For L_n=v_n alpha−u_n the relation L_(n−1)/L_n=−alpha_(n+1), together with Norm(alpha_(n+1))=−Q_n/Q_(n+1), telescopes to
    Norm(L_n) = (−1)^(n+1) Q_(n+1)/Q_0.
Thus a norm +N witness forces |Q_(n+1)|=2. This test is necessary before checking the actual pins and does not assume that a target ideal is principal. For the approximation theorem see [Khrushchev, Theorem 1.37](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/khrushchev.pdf#page=48).

For partial-quotient indices 1 through 2,499,999, accumulate a lower bound for v using blocks of at most 32. A block increases the entering v by a factor at least its continuant computed with incoming previous denominator zero. Replace each block factor by the largest power of 2 not exceeding it; this never overstates the denominator. The minimum logarithmic lower bound across all reads is 4,219,502. Therefore 2Y≥2^4219502 and the reconstructed start (16Y²−9)/63>Y²/4≥2^8439000>10^2540383. The last decimal comparison can be checked without logs using 2^1000000>10^301029.

## Exact constant-memory replay

```js
const D=((1n<<146n)+3n)/7n,N=(47n*D+16n)/9n,T=2500000;
function sqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function fl(a,b){return a/b-(a%b!==0n&&(a<0n)!==(b<0n)?1n:0n)}
const s=sqrt(D), roots=[
  19864875211981768429071999560028602345168385n,
  51760969264369690705413674519760419742836116n,
  21970664598113189825082017683696714185871026n,
  53866758650501112101423692643428531583538757n
], got=[];
for(const r of roots)for(const e of [1n,-1n]){
  // p is minus the odd P in the proof; both signed roots are scanned.
  let p=e*r;if(p%2n===0n)p+=N;
  let q=-2n*N,bits=0,k0=0n,k1=1n,t=0;
  for(let i=0;i<T;i++){
    if(i&&(q===2n||q===-2n))throw Error("candidate");
    const a=fl(p+s+(q<0n?1n:0n),q);
    if(i){
      if(a<1n)throw Error("bad quotient");
      [k0,k1]=[k1,a*k1+k0];
      if(++t===32||i===T-1){
        bits+=k1.toString(2).length-1; t=0; k0=0n; k1=1n;
      }
    }
    p=a*q-p;const rem=D-p*p;if(rem%q)throw Error("not integral");q=rem/q;
  }
  if(q===2n||q===-2n)throw Error("candidate at last index");
  got.push(bits);
}
if(got.join()!=="4223313,4222314,4223595,4223114,4219502,4220266,4222721,4221989")
  throw Error(got);
if(!((1n<<1000000n)>10n**301029n))throw Error("decimal bound");
```

The [earlier 110 height fence](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/collatz-cheap-square-mark-110-integral-height-fence-488386395-bits.md) is the historical model for a finite continued-fraction exclusion. The [shared ternary and dyadic pin criterion](https://github.com/eliottcassidy2000/math/blob/addabe7f361a42d17acbca3dd5f9b96ba9349004/research/collatz-146-shared-phase-exact-dyadic-pin-criterion.md) applies once a generator is actually supplied; the present bound holds even without its pins. The [four Pell rays in the earlier square-rival search](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/collatz-eleven-odd-terminal-29-square-rival-four-pell-rays.md) provide a separate example of why the named ideal orientation must survive the reduction.
