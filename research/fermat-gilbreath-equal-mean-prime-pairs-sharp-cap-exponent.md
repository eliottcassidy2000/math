# Equal-mean clean pair swaps: the sharp cap exponent is two-thirds conditionally

The [fixed-mean divisor inverse](https://github.com/eliottcassidy2000/math/blob/6a6fe2492f6c56ef7d1300225d31cbb0ff9ca8f2/research/gilbreath-clean-pair-diophantine-inverse-fixed-mean.md) exhausts pairs at a specified mean. The [unbounded-ratio family](https://github.com/eliottcassidy2000/math/blob/64b9e94214e886708ccd204135db9603a0a1010f/research/gilbreath-equal-mean-prime-swaps-unbounded-ratio-family.md) takes a different mean at each parameter and gives gains of order square root of the largest prime. Here is a sharper construction and a universal upper bound for the exponent and leading constant.

**Unconditional example.** The pair (40960009,137438929145038172159987) has exactly the same one-site survival as (81913607,81926407), namely 6710885539840025/6710885703680016. With exactly two live sites the latter clears them **838860697600003 times** as often. The replay gives recursive Lucas certificates for all four primes, including the 24-digit one. All four exceed the half-offset span 335, so they are collision-free for the literal shift-30 wheel with eleven marks.

## Algebraic upper bound for all pair swaps

With primes above 335 the allowed-class counts are even (prime minus eleven). Sort two different equal-mean banks into (a,b) and (c,d) with a<c≤d<b: taking a as the smallest forces b as the largest, since survival increases in each coordinate and matches across the two pairs. Put K=a(c+d−1)−cd. The same-mean identity gives b=(a−1)cd/K, so K is a positive even integer. The gain ratio, since complete clearance of two sites is 2 divided by the product, is

    R = ab/(cd) = a(a−1)/K.

In particular a≥√(2R). Also (c−a)(d−a)=a²−a−K. Along any sequence with R→∞, we have a→∞ and K/a²→0. Applying AM–GM to c−a and d−a gives

    cd ≥ 2a²−a−K + 2a√(a²−a−K) = (4−o(1))a².

Thus b=(R/a)cd ≥ (4√2−o(1))R^(3/2). With cap B on the largest prime, the resulting unconditional limsup bound is R/B^(2/3)≤2^(−5/3). Bounded-gain sequences give zero in this scaled comparison. The even-integer constraint on K is essential: it is a constraint on literal prime wheels, not arbitrary real thinning rates.

## Attaining the constant subject to Hypothesis H

For positive integer t put x=2t, a=x²−2, c=2a−x, d=2a+x. Now K=x²−a=2 is exactly the minimum possible, and b=(a−1)cd/2 is an even integer. The four primes required are the following four polynomials:

    4t²+9,
    8t²−2t+7,
    8t²+2t+7,
    128t⁶−232t⁴+134t²−13.

They are irreducible over Q: the quadratics have negative discriminant, and the sextic is irreducible mod 31 (checked by the gcd tests at exponents 31² and 31³ and the congruence at 31⁶). They have no fixed prime divisor of the product: above 12 the total degree is too small, and the replay gives surviving residues at 2,3,5,7,11. All leading coefficients are positive. Thus [Schinzel and Sierpiński's Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm) predicts infinitely many simultaneous prime values. Along those values b∼2a³ and R∼a²/2, so the upper constant 2^(−5/3) is attained in limsup. The example above takes t=3200 and is unconditional.

This optimizes only a *conditional two-site clearance ratio* in a CRT wheel. It does not establish the absolute clearance probability of the full marked row, consecutive endpoints, or Gilbreath's conjecture.

```js
const book=[["2",["0",[]]],["3",["2",["2"]]],["73",["5",["2","2","2","3","3"]]],["487",["3",["2","3","3","3","3","3"]]],["7793",["3",["2","2","2","2","487"]]],["40960009",["7",["2","2","2","3","3","73","7793"]]],["5",["2",["2","2"]]],["61",["2",["2","2","3","5"]]],["7",["3",["2","3"]]],["29",["2",["2","2","7"]]],["59",["2",["2","29"]]],["709",["2",["2","2","3","59"]]],["11",["2",["2","5"]]],["43",["3",["2","3","7"]]],["947",["2",["2","11","43"]]],["81913607",["5",["2","61","709","947"]]],["17",["3",["2","2","2","2"]]],["103",["5",["2","3","17"]]],["13",["2",["2","2","3"]]],["131",["2",["2","5","13"]]],["263",["5",["2","131"]]],["11047",["3",["2","3","7","263"]]],["44189",["2",["2","2","11047"]]],["81926407",["5",["2","3","3","103","44189"]]],["41",["6",["2","2","2","5"]]],["673",["5",["2","2","2","2","2","3","7"]]],["239",["7",["2","7","17"]]],["479",["13",["2","239"]]],["89",["3",["2","2","2","11"]]],["179",["2",["2","89"]]],["1889",["3",["2","2","2","2","2","59"]]],["3779",["2",["2","1889"]]],["7559",["13",["2","3779"]]],["67",["2",["2","3","11"]]],["269",["2",["2","2","67"]]],["3767",["5",["2","7","269"]]],["67807",["3",["2","3","3","3767"]]],["2034211",["2",["2","3","5","67807"]]],["137438929145038172159987",["2",["2","41","673","479","179","7559","1889","2034211"]]]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const pm=(a,e,n)=>{let t=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)t=t*a%n;return t;};
const proved=new Set(["2"]);
for(const [v,[root,fac]]of book.slice(1)){
 const n=BigInt(v),g=BigInt(root),F=fac.map(BigInt);
 if(F.reduce((a,q)=>a*q,1n)!==n-1n||fac.some(q=>!proved.has(q))||pm(g,n-1n,n)!==1n||
    F.some(q=>gcd(pm(g,(n-1n)/q,n)-1n,n)!==1n))throw Error("Lucas certificate");
 proved.add(v);
}
const polys=t=>[4n*t*t+9n,8n*t*t-2n*t+7n,8n*t*t+2n*t+7n,128n*t**6n-232n*t**4n+134n*t*t-13n];
for(const [q,t]of [[2n,0n],[3n,1n],[5n,0n],[7n,1n],[11n,0n]])if(polys(t).some(x=>x%q===0n))throw Error("local admissibility");
const Q=polys(3200n);if(Q.some(q=>!proved.has(String(q))))throw Error("prime witness");
const [a,c,d,b]=Q.map(q=>q-11n);
if((a-1n)*(b-1n)*c*d!==(c-1n)*(d-1n)*a*b||
 a*b!==838860697600003n*c*d||a*(c+d-1n)-c*d!==2n)throw Error("mean or gain");
const p=31, mod=x=>(x%p+p)%p, trim=f=>{while(f.length&&f.at(-1)===0)f.pop();return f;};
const inv=x=>{for(let i=1;i<p;i++)if(x*i%p===1)return i;throw Error("inverse");};
function rem(f,g){f=f.slice();while(f.length>=g.length){const i=f.length-g.length,u=f.at(-1)*inv(g.at(-1))%p;for(let j=0;j<g.length;j++)f[i+j]=mod(f[i+j]-u*g[j]);trim(f);}return f;}
function pgcd(f,g){while(g.length)[f,g]=[g,rem(f,g)];return f;}
function mul(f,g){let r=Array(f.length+g.length).fill(0);for(let i=0;i<f.length;i++)for(let j=0;j<g.length;j++)r[i+j]=mod(r[i+j]+f[i]*g[j]);return trim(r);}
const H=[-13,0,134,0,-232,0,128].map(mod);let x=[0,1];
for(let j=1;j<=6;j++){let z=[1];for(let k=0;k<31;k++)z=rem(mul(z,x),H);x=z;
 const y=x.slice();y[1]=mod((y[1]??0)-1);trim(y);
 if((j===2||j===3)&&pgcd(H,y).length!==1||j===6&&y.length)throw Error("irreducibility");
}
```
