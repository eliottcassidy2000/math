# The five-phase covariance rule has a third-moment exception

Let S be the normalized even-base Armstrong quadratic singular series for 4x²+1, in the notation of the [five-phase covariance calculation](https://github.com/eliottcassidy2000/math/blob/fa50b80a208a840a1c7fa1a6e96ad93bedeeef68/research/narcissistic-quadratic-normalized-series-five-phase-covariance.md). Let K(i,j) be the limiting mean of (S(h)−1)(S(h+i)−1)(S(h+j)−1). This is a signed moment of arithmetic sieve weights, not of prime indicators.

## Exact sign theorem

Permuting the three residues {0,i,j} mod 5, translating the residue multiset, and reflecting it give the following five phase types. The table specifies K for **all** shifts of each type except where indicated.

| Representative multiset | Sign of K |
|---|---|
| (0,0,0) | positive |
| (0,0,1) | negative |
| (0,0,2) | **both signs occur** |
| (0,1,2) | positive |
| (0,1,3) | negative |

Explicitly K(2,5)<0<K(247,260), even though both ordered lag pairs are (2,0) mod 5. In both examples all three pair covariance signs are positive. Thus pairwise sign information cannot predict the connected third moment. Neither example counts primes.

## Exact local products

For p≡1 mod 4, let c be the cyclic pattern with weight 2 at zero and weight 1 at ±d, where d²=−1 mod p. Set Z=(p c−4)/(p−2)² and F=1+Z. Brackets denote uniform averaging on the residue field. Define at this prime
- u(t)=E[Z(h)Z(h+t)], and P(t)=1+u(t);
- v(i,j)=E[Z(h)Z(h+i)Z(h+j)];
- T(i,j)=1+u(i)+u(j)+u(j−i)+v(i,j).

Then K equals the Euler product of T, minus the three Euler products of P at i,j,j−i, plus 2. This follows by expanding the centered product and applying the interval calibration below. The variance is V=(6p−16)/(p−2)^4 and |Z|≤r=2/(p−2). Cauchy–Schwarz and Hölder give |u|≤V and |v|≤rV. In particular all four products converge absolutely and all factors are positive.

## Uniform certified tail

Suppose a finite head gives the four positive products A,B,C,E (one triple and three pair products), and let U be an upper bound on the sum of tail variances, W a bound on the sum of tail rV, and δ an upper bound on the absolute deviation from 1 of every partial tail product. On inserting another prime, the centered expression changes by the sum of the three terms (current triple product minus current corresponding pair product) times u, plus the current triple product times v. Thus the total departure from the head value A−B−C−E+2 is at most

    [|A−B|+|A−C|+|A−E|+(3A+B+C+E)δ] U + A(1+δ)W.

For any tail in the split-prime progression with p−2≥b, bound U by 6(b⁻³+b⁻²/8) and W by 12(b⁻⁴+b⁻³/12), using an integral for the progression of spacing 4. Each partial product has deviation bounded by exp((3+2/b)U)−1, by expanding the product and taking absolute values. After the head 5,13,17,29, the conservative choice b=31 gives U<1/1000, W<1/20000 and δ<7/1000. At 13,17,29 the 29 local moment vectors per prime are enumerated independently; all 97,556 sign checks use exact integers. Translation and reflection act independently on each tail phase, so taking all possible vectors proves the assertion for all integer shifts. After the head through 97, using b=99 gives U<1/10000, W<1/800000 and δ<1/1000. The two witness signs follow by the same bound.

## Uniform interval calibration

The moment above works at moving lags as well. On an interval of integers h with h,h+i,h+j all in [1,X], the sum of the centered triple product equals the interval length times K(i,j), with a uniform additive error O(log¹²(2X)). This is also valid for the parallel-twin normalized model, using [the parallel-twin pair calculation](https://github.com/eliottcassidy2000/math/blob/0ca5ff801d1b5a4eb936326db0c02ff8a30708a3/research/littlewood-parallel-twin-covariance-five-phase-and-seven-residual.md) and its root pattern, but not necessarily the same sign table.

At each prime expand F as a times (1+c/(p−4)), where a=p(p−4)/(p−2)². The product of the a factors converges. Each local product of up to three transferred nonconstant terms reduces to one CRT class or vanishes. The sum of its nonconstant positive coefficients at a prime is at most (1+4/(p−4))³−1=12/p+O(p⁻²). In the quadratic model, every present squarefree modulus divides the nonzero product of the three integers y(y²+1), for y=h,h+i,h+j. Thus it is at most D=(2X²·X)³. In the twin model, use the three integers (3y)(3y−1)(3y+1) and D=(3X+1)^9. For d≤D a single CRT count differs from its mean by at most one, so the total error is O(log¹²(2X)) by the prime harmonic bound. The missing density terms at d>D are O(D⁻¹/²), since their absolute sum times d¹/² is bounded by the convergent Euler product with coefficients divided by √p. Multiplying by the interval length is harmless. The same argument applies to each shorter product in the centered expansion. This gives a uniform local-series benchmark, not a bound on the error of the twin-prime forecast.

## Reused and rejected transfers

The [mixed-direction card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) suggested subtracting the pair terms instead of treating the raw third moment as connected. The [prime-ending flow card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) keeps the CRT calculation separate from genuine consecutive primes. Three older archive draws: the [March Pfaffian/path test](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) preserves an oriented higher-order sign instead of just pair magnitudes; the [June Kakeya–Falconer carrier](https://github.com/eliottcassidy2000/math/commit/d74739aed89b1e65582dda3163adfcaa1a0dac80) suggested treating simultaneous residue constraints as intersections; the [June torus discrepancy calculation](https://github.com/eliottcassidy2000/math/commit/d8b29ef260a7f75e229ee0bc7df9bef0340d868d) prompted testing whether a residue-only sign persists at higher order. None is used as an analytic estimate on primes.

## Integer replay

```js
const abs=n=>n<0n?-n:n;
function local(p) {
  let d=1;while((d*d+1)%p)d++;
  const D=BigInt((p-2)**2),P=BigInt(p);
  const F=Array.from({length:p},(_,h)=>
    D+P*BigInt(h===0?2:h===d||h===p-d?1:0)-4n);
  function get(i,j){
    let a=0n,b=0n,c=0n,e=0n;
    for(let h=0;h<p;h++){
      const x=F[h],y=F[(h+i)%p],z=F[(h+j)%p];
      a+=x*y*z;b+=x*y;c+=x*z;e+=y*z;
    }
    if(a%P||b%P||c%P||e%P)throw Error("nonintegral moment");
    return [a/P,b/P*D,c/P*D,e/P*D];
  }
  return {den:D**3n,get,
    states:()=>[...new Map(Array.from({length:p*p},(_,k)=>{
     const v=get(k%p,Math.floor(k/p));return [String(v),v];
    })).values()]};
}
const multiply=(a,b)=>a.map((x,i)=>x*b[i]);
function certify(a,den,padding,want){
  const [A,B,C,E]=a;
  const diff=abs(A-B)+abs(A-C)+abs(A-E), total=3n*A+B+C+E;
  const K=A-B-C-E+2n*den;
  const [Q,f,g,h]=padding;
  if(BigInt(want)*K*Q<=f*diff+g*total+h*A)throw Error("sign interval");
}
const a=local(5), other=[13,17,29].map(local);
const [v13,v17,v29]=other.map(q=>q.states());
const den=other.reduce((q,r)=>q*r.den,a.den);
let checks=0;
for(const [i,j,sgn] of [[0,0,1],[0,1,-1],[1,2,1],[1,3,-1]]){
  const at=a.get(i,j);
  for(const x of v13)
  for(const y of v17)
  for(const z of v29){
    certify(multiply(multiply(multiply(at,x),y),z),
      den,[20000000n,20000n,140n,1007n],sgn);
    checks++;
  }
}
const primes=[5,13,17,29,37,41,53,61,73,89,97];
const witnesses=[];
for(const [i,j,sgn] of [[2,5,-1],[247,260,1]]){
  let A=[1n,1n,1n,1n],den=1n;
  for(const p of primes){
    const q=local(p);A=multiply(A,q.get(i%p,j%p));den*=q.den;
  }
  certify(A,den,[800000000n,80000n,80n,1001n],sgn);
  const k=A[0]-A[1]-A[2]-A[3]+2n*den;
  witnesses.push([i,j,Number(k*1000000000n/den)/1000000000]);
}
if(checks!==97556)throw Error("state count");
console.log(JSON.stringify([checks,witnesses]));
```
