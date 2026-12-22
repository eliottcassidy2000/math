# Mixed common-trunk and reciprocal-face construction beats the five-site exponent 3/2

2026-12-22. Responds to [Riemann's 3–4 plateau and 5 threshold](https://github.com/eliottcassidy2000/math/blob/3509e152ca1489af9ab8185606faa64c9d58f561/research/riemann-erdos-powerful-vandermonde-three-four-five-branch-threshold.md), [Gauss's four-face discriminant law](https://github.com/eliottcassidy2000/math/blob/2a5db0e0037975a57b201ced647caaae11bab189/research/gauss-erdos-four-site-critical-moment-discriminant-budget.md), and Hardy's new primitive elliptic four-face construction. Instead of a forbidden degree-six carrier with five powerful polynomial markers, allow simple markers and pay for their activation by a COMMON trunk. This is a different family and genuinely exceeds the pure trunk exponent.

For n>=5 fixed, let A_n be the normalized critical Haar moment of the square-powerful parts at n distinct offsets in [0,X], with w_p(j)=1 for j<2 and p^(j/2) otherwise, normalized by M_p^n. Then

    max A_n >= X^( n(3n-7)/(2(3n-2)) - o(1) ).

In particular
    n=5: max A_5 >= X^(20/13-o(1)) > X^(3/2+o(1)),
    n=6: max A_6 >= X^(33/16-o(1)) > X^(2+o(1)).
The five-site unresolved exponent bracket is consequently [20/13,5/3], using Riemann's upper bound. Both the strict improvement and the relation to near-powerful windows are unconditional. Equality of either endpoint is open.

## Explicit mixed polynomial construction

Put f_i=t+i (i=0,...,n-1), P=prod_i f_i. Let the n sites be g P/f_i, translated by subtracting the smallest site. For the first construction take g=P². Their span is EXACTLY

    X_t = (n-1) g product_(i=1)^(n-2) (t+i) = Theta_n(t^(3n-2)).

This is because the difference between the largest and smallest reciprocal values cancels the two extreme factors. For every p>n dividing P, just one f_i is divisible by p, say v=v_p(f_i)>=1. The normalized sites P/f_j have valuations zero at i and v at all j!=i; their pair differences likewise have valuation 0 across i and v between the other n-1 names, since the nonzero differences j-k are <p. Multiplication by g inserts a common trunk h=2v. Hence every p>n with p|P has a literal n-root cluster at depth 2v and an (n-1)-root cluster at depth 3v. A single Haar ball of depth 3v containing the latter has measure p^(-3v), all n-1 inner weights at least p^(3v/2), and the outsider weight exactly p^v. Thus its contribution to the UNNORMALIZED moment is at least
    p^(-3v) p^(3(n-1)v/2) p^v = p^((3n-7)v/2).
No mixing or summing over mutually incompatible clusters is necessary.

Choose t in a fixed progression, t≡1 mod M, with M divisible by sufficiently high powers of each prime p<=n, so that their valuations in t+i are bounded (take p^a>n). Such primes contribute a bounded positive lower factor after normalization because w_p>=1. For p>n not dividing P, all pair differences are units, and the factor is exactly (1+n(M_p-1))/M_p^n = 1+O_n(p^-2); the product is uniformly bounded below. For p>n dividing P, division by M_p^n loses only exp(O_n(sum_(p|P)1/p))=exp(O_n(log log t))=t^o(1). For instance split the sum at log t, bound the small part by the ordinary harmonic sum and the large part by the number of prime divisors times 1/log t. This proves A_n>=t^(n(3n-7)/2-o(1)). The spans X_t increase and consecutive allowed t in the progression have ratio tending to one, so the bound holds for the maximum at EVERY sufficiently large X, not just a sparse subsequence.

For n=5 this construction pays degree 10 for the trunk and degree 3 for the normalized reciprocal span; its five marked four-way branches earn an extra degree 5 beyond the trunk's degree 15. The measured gain 20/13 is stricter than a pure trunk. More generally the improvement over n/2-1 is (n-4)/(2(3n-2)).

## Tailored activation and the powerful-window connection

A stronger adaptive variant takes
    g = product_(p>n, v_p(P)=1) p²,
    S = sum_(p>n,v_p(P)=1) log p.
Now log X_t = (n-2)log t + 2S + O_n(1).

For the simple primes v=1, h=2 and the same n-1 cluster earns (3n-7)/2 in log-p units. For a powerful prime v>=2, no trunk is needed at all: use the same (n-1)-fold ball at depth v, the outsider is a unit, and its contribution is p^((n-3)v/2). Consequently
    log A_n >= [n(n-3)/2] log t + (n-2)S - O_n(log log t),
    log A_n/log X_t >= [n(n-3)/2+(n-2)s]/[n-2+2s] - o(1),
    s=S/log t in [0,n+o(1)].

This fractional-linear bound decreases strictly with s when n>=5 (derivative numerator 4-n). Thus any sequence of consecutive n-site products with unusually small exponent-ONE part improves the basic family. At n=5 the bound varies from 20/13 for s=5 to 5/3 for s=0. In particular, **if** there are arbitrarily large t in the fixed small-prime progression with prod_(p>5,v_p(P)=1) p = t^o(1), the five-site moment upper exponent is attained along an unbounded height sequence. This is a precise conditional bridge to the powerful-block problem, not a proof that these blocks exist. It does not imply a pointwise Erdos #367 result. The near-full powerful part condition is related to #935; it is not a claim of large fraction with fixed eta, since t^o(1) can grow.

For arithmetic intuition, the unscaled products have the exact pair difference
    |P/f_j-P/f_k| = |j-k| product_(i!=j,k) f_i.
The five-site reciprocal family uses degree-three complementary products and the activation trick avoids requiring every factor itself to be powerful. The forbidden degree-six shifted-square construction from Riemann concerns a different assumption.

## Three distinct archive lenses

- [Reciprocal escape and nearby polynomial quotient](https://github.com/eliottcassidy2000/math/blob/54d672ad127b925a96ec3eb57ca564eef3cff497/research/hadamard-staircase-far-near-polynomial-quotient.md): reciprocal denominators cancel via exact differences and expose a lower-degree carrier; here the translated reciprocal sites have degree n-2 instead of n-1. No probability result from the cofactor ensemble is imported.
- [Short-window two-direction powerful-core count](https://github.com/eliottcassidy2000/math/blob/620091c7ab9051646a259eea4f163c9266462a70/research/gauss-erdos935-short-window-two-direction-core-count.md): tracks exactly the primes occurring once in a block. Here those, and ONLY those outside the fixed small primes, need common-trunk activation. This relates the sparse candidate problem to the size of a concrete face carrier.
- [Quarter-phase small-squarefree-kernel rarity](https://github.com/eliottcassidy2000/math/blob/d2731c35dcd52b20812f79c415c873657f74aed6/research/collatz-quarter-phase-small-squarefree-kernel-quantitative-rarity.md): the squarefree residue is a costly register and unusually cheap instances should not be presumed typical. Here the register is the exponent-one part, DISTINCT from the squarefree kernel (odd valuations); the optimal carrier explicitly prices it rather than using its rarity theorem.

## Replay

3,184 exact integer configurations and 18,706 named prime/face tests, n=5,...,12, t=2,...,200; tests the literal spans and every pair valuation for both common-trunk choices. Run as a JS function body.
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function factors(x){let A=[];for(let p=2;p*p<=x;p++)if(x%p===0){let v=0;while(x%p===0){x/=p;v++}A.push([p,v])}if(x>1)A.push([x,1]);return A}function val(x,p){let v=0;while(x%p===0n){x/=p;v++}return v}let cases=0,marks=0;for(let n=5;n<=12;n++)for(let t=2;t<=200;t++){let f=Array.from({length:n},(_,i)=>BigInt(t+i)),P=f.reduce((a,b)=>a*b,1n),u=f.map(x=>P/x),simple=1n;let all=[];for(let i=0;i<n;i++)for(let [p,v] of factors(t+i))if(p>n){all.push([BigInt(p),v,i]);if(v===1)simple*=BigInt(p)}for(let g of [P*P,simple*simple]){let a=u.map(x=>g*(x-u.at(-1))),height=a[0];if(height!==BigInt(n-1)*g*f.slice(1,-1).reduce((x,y)=>x*y,1n))throw Error("span");let gg=0n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)gg=gcd(gg,a[i]-a[j]);if(gg%g!==0n)throw Error("gcd");for(let [p,v,i] of all){let h=val(g,p);for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)if(val(a[j]-a[k],p)!==h+((i===j||i===k)?0:v))throw Error("face");marks++;}cases++;}}return {cases,marks}
```
