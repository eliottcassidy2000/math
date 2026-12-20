# Near-optimal genuine CRT banks force a named prime prefix

[Euler's dispersion construction](https://github.com/eliottcassidy2000/math/blob/9d269a123a7383314cf0025683ee952d6d6eb6c2/research/euler-gilbreath-crt-real-bank-near-relaxed-budget.md) put the genuine length-23 supremum within 2.2·10⁻¹¹ of the relaxed bound B. There is an actual gap from B, and the genuine supremum can be enclosed in a **10⁻²³ interval**. Every strictly winning bank above the new lower bound contains the first 127,945 fresh primes and **11,769,343**.

Let T be the mass of the [full prime prefix defining B](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md). Write U−Vx for its normalized 32-minus-30 advantage after one further weight x, t=U/V, a=1/(11769343−27), and W=4P₁−16P₂+16P₄ for its prefix products. The genuine supremum is in [B₂−10⁻²³,B₂], where

    B₂ = T+a+(U−Va)/(V−Wa),
    2.60233905050948·10⁻²⁰ < B−B₂ < 2.60233905050949·10⁻²⁰.

## The price of omitting a named prime

The coefficient on the product of a pair with its sum fixed is 4(A₁−4A₂+4A₄), with A_j the products over all other slots. On the earlier rectangle log 2≤mass≤log 3, weights ≤1/64, it is strictly less than −1/8: the parenthesis divided by A₁ is at most 1−(96/25)/3+4/27<−1/8, and A₁≥3^(−64/63)>1/4. Greedy envelopes are affine within their last slot with absolute slopes ≤16 by summing absolute coefficients times degrees. A deficit can therefore force a named slot even though the coarse comparison retains only total mass (the atlas's mandatory coverage at equality).

If any prefix prime is omitted, the most favorable resulting cap list omits the last prefix weight c=1/(1698349−27). In the two final slots, the greedy upper envelope replaces (c,u) by (d,c+u−d), where d=1/(1698377−27) and u is the remaining mass beyond T. This costs at least (c−d)(d−u)/8. For B−3·10⁻²⁰<X≤B we have c−d>9.7·10⁻¹², u≤t<8.5·10⁻⁸, and d−u>5·10⁻⁷. The cost exceeds 6·10⁻¹⁹, whereas the unhindered envelope has slack at most 16(B−X)<4.8·10⁻¹⁹. Hence the entire prefix is mandatory in this interval.

After the full prefix every further weight must be strictly below t, because appending even one weight ≥t ties or loses and by the [single-reversal law](https://github.com/eliottcassidy2000/math/blob/4af5eebc112d51f63267bdb85d82ff6b7aee8771/research/gilbreath-carrier-crt-single-crossing.md) adding others then loses. The largest allowed prime weight is a, next b=1/(11769347−27). At mass X near B₂, let v=X−T−a. With a present, packing remaining mass as a single slot gives the upper advantage U−Va−(V−Wa)v; its zero is B₂. Without a, the favored relaxation instead uses (b,a+v−b) in place of (a,v). It costs at least (a−b)(b−v)/8>3·10⁻²²: here v<2.001·10⁻¹³, a−b>2.88·10⁻¹⁴, b−v>8.49·10⁻⁸. For B₂−10⁻²³<X≤B the potential positive slack is ≤16·10⁻²³. In each comparison the remainders lie inside the next capacity; e.g. after removing c or a, the last slot is respectively <8.51·10⁻⁸ or <2.30·10⁻¹³, both below the next available cap. This forces a in the stated range and rules out winners above B₂.

For the lower bound keep the prefix and a, and diffuse (U−Va)/(V−Wa)−10⁻²³ over arbitrarily large distinct primes. The remaining fractional mass before this subtraction is <r=t−a<2.001·10⁻¹³. Thus Euler's quadratic error bound 18r² is strictly less than the linear margin 0.4·10⁻²³. Finite approximants win and tend to B₂−10⁻²³. The exact deficit formula is B−B₂=r(−W)/(a⁻¹V−W).

## Integer replay

In the linked `primeFill` return object insert `products:z.map(q=>q.map(String)),` and append:

```js
const N=10n**45n,Z=primeFill().products.map(q=>q.map(BigInt));
const U=[-N+4n*Z[0][0]-4n*Z[1][1]+Z[2][0],-N+4n*Z[0][1]-4n*Z[1][0]+Z[2][1]];
const V=[4n*Z[0][0]-8n*Z[1][1]+4n*Z[2][0],4n*Z[0][1]-8n*Z[1][0]+4n*Z[2][1]];
const Q=[-4n*Z[0][1]+16n*Z[1][0]-16n*Z[2][1],-4n*Z[0][0]+16n*Z[1][1]-16n*Z[2][0]];
const d=11769343n-27n;
const lo=(U[0]*d-V[1])*N/(V[1]*d),hi=(U[1]*d-V[0])*N/(V[0]*d)+1n;
const bot=lo*Q[0]/(d*V[1]+Q[1]),top=hi*Q[1]/(d*V[0]+Q[0])+1n;
if(String(bot)!=="26023390505094835182873649"||String(top)!=="26023390505094835182873650")throw Error("gap");
if(!(lo>0n&&hi*10n**16n<2001n*N&&5n*V[0]>2n*N))throw Error("remaining mass");
const prime=n=>{if(n%2===0)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true};
const start=Number(27n+V[0]/U[1])+1;
if(start!==11769316||27n+V[1]/U[0]!==11769315n)throw Error("cap cutoff");
if(!prime(11769343)||!prime(11769347))throw Error("tail primes");
for(let p=start;p<11769347;p++)if(p!==11769343&&prime(p))throw Error("earlier tail prime");
```

Scope: fixed-carrier CRT survival. Neither attainment nor a consecutive-prime statement is asserted.
