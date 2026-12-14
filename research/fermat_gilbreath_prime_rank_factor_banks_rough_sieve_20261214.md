# Fixed masks can escape a growing bank of consecutive-prime launches

[Heraclitus's fixed physical-window theorem](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) leaves open the distinction between physical distance and the number of prime launches. For a fixed admissible set of addresses, a roughness sieve and an average-span bound bridge that distinction without asserting anything about actual fold-selected hot masks.

## Statement

Let A be a fixed nonempty set of positive half-gap addresses, r=|A|, B≥max A fixed, and assume {0}∪2A is admissible. Let z=z(X) tend to infinity and let K=K(X)≥1 be integral. Suppose

    (log z)^r = o(log X),
    (K+1) log X (log z)^r = o(z).

Call p_i∈[X,2X] good when:

1. Every marked p_i+2a, a∈A, has least prime factor >z.
2. The next prime is >p_i+2B (so every mark is actually composite).
3. Both endpoints p_(i−K−1), p_(i+K+1) lie within physical distance z of p_i.

Among the primes in [X,2X], the proportion of good launches is asymptotic to

    V_A(z) = product_(ℓ prime ≤ z) (1 − ν_ℓ/(ℓ−1)),
    ν_ℓ = |{−2a mod ℓ : a∈A} ∖ {0}|.

In particular it is asymptotic to c_A/(log z)^r with c_A>0. At every such launch, **each marked label is coprime to every distinct odd label anywhere in [p_(i−K−1),p_(i+K+1)]**. This covers the entire prime corridors for the K neighbouring launches on either side, not just their marked cells. It also misses any fixed cache of factors eventually. For any C≥0 one may take K≤(log X)^C and z=(log X)^(C+2); for any 0<β<1/r, one may take K≤exp((log X)^β) and z=exp(2(log X)^β).

## Proof

**Sift on the launch prime.** On prime launches X≤p≤2X put F(p)=∏_(a∈A)(p+2a). For a square-free d with all prime factors ≤z, the reduced residues annihilating F(p) modulo d have number ν(d)=∏_(ℓ|d)ν_ℓ by CRT. The set counted therefore has main term L·ν(d)/φ(d), where L=li(2X)−li(X), and error at most ν(d)Δ(d), where Δ(d) is the largest reduced-class prime-count discrepancy in the interval. There are no exceptions from launch primes dividing d since we only use d≤X^(1/3). The admissibility hypothesis makes 0≤ν_ℓ/(ℓ−1)<1. Outside the finite set of divisors of the offsets and their differences, ν_ℓ=r, hence this is a fixed sieve-dimension r problem and V_A(z)∼c_A/(log z)^r by Mertens.

Use the [fundamental lemma of the combinatorial sieve](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf), with upper and lower weights of magnitude ≤1, level D=X^(1/3), and s=log D/log z→∞. The relative main-term errors tend to zero. The summed remainder is o(L V_A(z)): indeed ν(d)≤r^ω(d), and the [Bombieri–Vinogradov theorem](https://doi.org/10.1112/S0025579300005313) gives ∑_(d≤D)Δ(d)≪_J X(log X)^(-J) for arbitrary J. Trivially Δ(d)≪ X τ(d)/d on this range. By Cauchy–Schwarz,

    ∑_(d≤D) ν(d)Δ(d)
      ≤ (∑Δ(d))^(1/2) (∑ r^(2ω(d)) Δ(d))^(1/2)
      ≪ X (log X)^(-M)

for any M by taking J sufficiently large. For the second sum, the elementary truncated Euler product (restricting to square-free d suffices) is bounded by a fixed power of log X. Thus condition 1 alone has proportion (1+o(1))V_A(z).

**Remove short immediate gaps.** For each of the finitely many shifts 2j≤2B the standard upper-bound sieve for the two linear forms n and n+2j has count O_B(X/(log X)^2); see the [two-prime sieve application](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf). Equivalently this follows by the same prime-launch upper sieve with A={j}, z=X^ε and small fixed ε. The first hypothesis makes the discarded count o(L V_A(z)).

**Remove overly wide prime-rank windows.** The hypotheses imply K=X^o(1); the prime number theorem ensures that the endpoint indices for every launch in [X,2X] lie in [X/2,3X] for large X. In the sum of the two endpoint distances over all launch indices in [X,2X], each ordinary adjacent prime gap occurs at most 2(K+1) times. Their physical lengths telescope, so the sum is O((K+1)X). Markov removes O((K+1)X/z) launches violating condition 3, which is o(L V_A(z)) by the second hypothesis. No independence between roughness and rank spans is assumed or needed.

**Gcd conclusion.** An odd common prime divisor of a marked label and a distinct odd bank label divides their nonzero half-difference, at most (z+2B)/2<z for sufficiently large X. This contradicts condition 1.

## Genuine finite fixture and scope

At p=1,376,591 the next prime is 1,376,603. The marks with A={1,3} have least factors 977 and 883. The rank −129 and +129 endpoints are 1,374,833 and 1,378,271. The largest distance from either mark to any point of that whole interval is 1,764, strictly less than 2·883=1,766. Thus the full odd bank containing the 128 nearest prime corridors in each direction supplies no shared factor to either marked composite. The admissibility and exact factor claims can be checked by this independent sieve.

```js
const n=1380000,spf=new Int32Array(n),p=[];
for(let x=2;x<n;x++)if(!spf[x]){
 spf[x]=x;p.push(x);for(let y=x*x;y<n;y+=x)if(!spf[y])spf[y]=x;
}
const x=1376591,i=p.indexOf(x),marks=[x+2,x+6],u=p[i-129],v=p[i+129];
const width=Math.max(...marks.flatMap(m=>[m-u,v-m]));
if(p[i+1]!==1376603||u!==1374833||v!==1378271||width!==1764||
   marks.map(m=>spf[m]).join()!=="977,883")throw Error("fixture");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(const m of marks)for(let y=u;y<=v;y+=2)if(y!==m&&gcd(m,y)!==1)throw Error("partner");
```

This is a fixed-address obstruction, not a claim that the actual Gilbreath fold selects any of these masks or that a rank-bounded bank cannot use nonlocal or independently fabricated anchors. It closes the rank-window loophole only for fixed admissible masks. The prime-dependent selection of unpaid addresses remains the critical unresolved point.

## Power-size rank reach, using the concurrent two-scale sieve

[Lagrange's stronger physical input](https://github.com/eliottcassidy2000/math/blob/20d8e6192fe7b01e88a93d84f3bfcdeda168280d/research/gilbreath_power_radius_factor_bank_sieve_obstruction_20261214.md) removes the one-scale restriction above if we seek a lower count rather than the asymptotic. His two-scale sieve gives ≫_A X/(log X)^(r+1) launches with all marks composite and X^δ-rough and with the next prime more than 2 floor(sqrt(log X)) away, for some sufficiently small δ>0. The proof uses a higher sifting threshold specifically at a putative prime mark, to retain enough of the rough main term.

Apply the same mean-span bound with z=X^δ. It remains valid for K=o(X/log X), and therefore throughout the range considered here. The number of launches whose K+1 rank endpoints do not fit within distance z is O((K+1)X/z). For K=o(X^δ/(log X)^(r+1)), this is negligible compared with the two-scale lower bound. Thus, in every sufficiently large dyadic interval, ≫_A X/(log X)^(r+1) launches evade even the full odd-label bank across their K neighbouring consecutive-prime corridors; for instance, take K=floor(X^(δ/2)). The lower bound is unconditional using the stated sieve input and does not assume independence. In contrast to [Hardy's simultaneous fixed-rank padded-block theorem](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md), only the central launch has a prescribed rough mask here, while the number of neighbouring launches can grow as a power.
