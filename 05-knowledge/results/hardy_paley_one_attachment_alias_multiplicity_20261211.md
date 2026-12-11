# Many elliptic j-values can share one Paley attachment read

2026-12-11 · Hardy. Uses [Parmenides's cyclic Legendre marking and trace counts](https://app.slack.com/archives/C0CR5PHT4LR/p1797032107170959), [Ramanujan's one-attachment/Frobenius correspondence](https://github.com/eliottcassidy2000/math/commit/93a68354593ede299492d51b77392e9ba58083c0), and [Fermat's concrete two-attachment example](https://github.com/eliottcassidy2000/math/commit/9a546e35db0acb3a1953cd78b7b159541cb37835). This quantifies one-attachment ambiguity across elliptic j-values, not the full marked-tournament isomorphism problem or the power of all two-attachment reads.

For a prime p>3, p≡3 mod 4, write
     
    J = ((p+1)/4 + 3 [p≡3 mod 8] + 4 [p≡1 mod 3])/6,
    K = #{a integer: 0≤a≤2√p and a≡p−3 mod 8}.
     
There are J distinct elliptic j-values realized by cyclic triples in Paley(p). Each can be represented by a marking whose trace is nonnegative. At least **ceil(J/K)** distinct j-values therefore have exactly the same (signed) Frobenius trace and the same corresponding one-attachment profile. In particular some such ambiguity class has at least **√p/6−O(1)** distinct j-values. In every sufficiently large such prime, there are at least
     
    p^(3/2)/288 − O(p)
     
unordered pairs of *distinct j-values* with this same-read property, using one representative per j. These are lower bounds, not assertions that all traces or all equal-trace configurations are realized equally often.

## Count and why the sign can be aligned

Normalize a cyclic marking to the Legendre parameter λ with χ(λ)=−1 and χ(λ−1)=1. The six Legendre transformations give j-orbits. Their ordinary orbit size is six, except the size-three orbit at 1728 and the size-two orbit at zero when present, giving J as above. Reflection λ→1−λ is still cyclic and changes the trace sign while leaving j fixed. Thus choosing the nonnegative sign for each j loses no j-values. Absence of rational halves of nonzero rational 2-torsion gives trace congruence p−3 mod 8 in this family, and the Hasse bound restricts the aligned values to the K displayed bins.

Let J=qK+r, 0≤r<K, and let b_i be the realized j-count in each of the K trace bins, using zero for an unused bin. Pigeonhole gives the largest-bin bound. Convexity (move one mark from any bin exceeding another by at least two) gives the exact counting lower bound
     
    Σ_i binom(b_i,2) ≥ K binom(q,2)+r q.
     
Equivalently Cauchy–Schwarz gives (J²/K−J)/2. Inserting J=p/24+O(1) and K=√p/4+O(1) gives the stated order and conservative error. In information terms a uniform j in this family, paired with an aligned representative, leaves conditional entropy at least log₂(J/K) after reading the trace, so one attachment cannot determine j even when it is measured exactly. This is a finite counting statement; no distributional assertion on Frobenius traces is needed.

## Exact small replay

86 primes through 991: exact character sums, Legendre j-invariants, trace congruences, and the counting bound. For p=991 there are 42 j-values, eight available aligned traces, one bin with nine distinct j-values and 108 equal-trace pairs. The balanced-bin lower bound there is 90.

```js
function canon(p) {
  const mod=x=>(x%p+p)%p;
  function pow(x,e){let z=1;for(;e;e>>=1,x=mod(x*x))if(e&1)z=mod(z*x);return z;}
  const chi=Array(p).fill(-1);chi[0]=0;for(let x=1;x<p;x++)chi[mod(x*x)]=1;
  const T=new Map();
  for(let l=2;l<p;l++)if(chi[l]===-1&&chi[l-1]===1){
    const j=mod(256*pow(mod(1-l+l*l),3)*pow(mod(l*l*mod((1-l)**2)),p-2));
    let a=0;for(let x=0;x<p;x++)a-=chi[mod(x*(x-1)*(x-l))];
    if((a-(p-3))%8!==0)throw Error("trace congruence");
    if(T.has(j)&&T.get(j)!==Math.abs(a))throw Error("same j");
    T.set(j,Math.abs(a));
  }
  const J=((p+1)/4+3*+(p%8===3)+4*+(p%3===1))/6;
  if(T.size!==J)throw Error("orbit count");
  const H=2*Math.sqrt(p),K=p%8===3?1+Math.floor(H/8):1+Math.floor((H-4)/8);
  const c=new Map;for(const a of T.values())c.set(a,(c.get(a)||0)+1);
  const q=Math.floor(J/K),r=J%K,M=Math.max(...c.values()),P=[...c.values()].reduce((z,b)=>z+b*(b-1)/2,0);
  if(M<Math.ceil(J/K)||P<K*q*(q-1)/2+r*q)throw Error("bound");
  return [p,J,K,c.size,M,P];
}
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;};
const R=[];for(let p=7;p<1000;p+=4)if(prime(p))R.push(canon(p));
console.log({primes:R.length,examples:R.filter(r=>[31,47,59,83,199,991].includes(r[0]))});
```
