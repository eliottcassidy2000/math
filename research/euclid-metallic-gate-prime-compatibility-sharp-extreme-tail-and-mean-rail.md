# Metallic spine gates: prime compatibility, sharp extreme/tail, and a deterministic mean correction

Extends [Gauss's metallic maximum-gluing/WSS gate](https://github.com/eliottcassidy2000/math/blob/76fe80dea8c246124efed970cf31b3ec43b08506/research/gauss-metallic-spine-maximal-gluing-wallsunsun-gate.md). Fix a positive integer a, Δ=a²+4, U_0=0,U_1=1,U_n=aU_(n-1)+U_(n-2), and m=k+1. A prime p is eligible when p∤2aΔ. Let M=[[a,1],[1,0]], h_p=ord_p(M²), ε_p=(Δ/p). Then h_p | p−ε_p (from the two eigenvalues, whose product is −1). Define the **positive-sign, q=0 ramified gate** at p to mean exactly Gauss's positive U_(2k+1) sign on D=U_(2k+2)/a divisible by p and q=0 mod p. Its occurrence at a given m is

    E_p(m):  h_p | m,   m ≡ −a² (mod p).

Indeed M^(2m)=U_(2m)M+U_(2m−1)I. The positive sign is equivalent to M^(2m)=I mod p. Gauss's Cassini computation gives q ≡ (a²+m)/a² mod p on this branch. The depth is the base valuation, since m≠0 mod p. No assumption about WSS primes.

Let N_a(m) count these gates over all eligible primes; only finitely many can occur as all must divide m+a².

## 1. Exact compatibility graph and all joint densities

For a finite prime set S put P=∏_(p∈S)p and H=lcm_(p∈S) h_p. All gates in S coexist iff gcd(P,H)=1, since the only two aggregate conditions are m=0 mod H and m=−a² mod P. In that case their intersection is a single class mod PH with density (PH)^−1.

Equivalently forbid an edge p—q exactly when p|h_q or q|h_p. This is a literal prime-interdependence graph: pairwise coexistence suffices for all higher coexistence (a flag nerve, unlike the ternary root-bank example). Every directed dependency p|h_q goes from a smaller odd prime to a larger prime, since h_q divides q±1. For a compatible pair the ratio of joint density to the product of the marginal densities is gcd(h_p,h_q); incompatible pairs have zero joint mass. Thus shared order factors create exact enhancement, while cross-prime divisibility creates total repulsion. The finite gate-count generating polynomial is
   
    E[(1+z)^N_S] = Σ_(I independent subset S) z^|I| / [ (∏_(p∈I)p) lcm_(p∈I)h_p ].

This counts actual congruences, not an independence heuristic.

## 2. Sharp extremal count

For every fixed a,

    max_(2≤m≤X) N_a(m) ~ log X / log log X.

Upper: the product of r active primes divides m+a², and even r! has logarithm r log r−O(r).

Lower: fix any integer B divisible by 4Δ and 2. Take every prime p∈(Y,2Y] with p=1 mod B (large Y). Quadratic reciprocity gives ε_p=+1, so h_p |p−1. Since p−1 is an even integer <2Y, no odd prime in (Y,2Y] divides it. All these primes are mutually compatible. Their joint modulus PH satisfies

    log P = (1+o(1))Y/φ(B),
    log H ≤ log B + ψ(2Y/B) = (2/B+o(1))Y,

using H|B·lcm(1,...,floor(2Y/B)). The prime number theorem in fixed progressions (e.g. [Koukoulopoulos](https://doi.org/10.1112/S0010437X12000802)) also gives r=(1+o(1))Y/[φ(B)log Y]. For any η>0, choose Y=log X/(1/φ(B)+2/B+η), rounded down. Then the CRT delivers a positive m≤PH≤X. For large Y, H>1 so m≥2. This gives a lower asymptotic coefficient arbitrarily close to 1/(1+2φ(B)/B). Take B with increasingly many prime factors and then let X→∞ for each fixed B. No uniform PNT-in-B estimate or prime gaps hypothesis is needed. Since φ(B)/B→0 along that choice, the coefficient tends to 1.

## 3. Natural limiting law and sharp logarithmic tail

Let m be Haar on the profinite integers for the limiting CRT model. The first moment µ_a=Σ_p 1/(p h_p) converges rapidly. In fact, for p∈(Y,2Y] and h_p=h, every such prime divides the nonzero integer U_(2h), of logarithm O_a(h). There are O_a(h/log Y) such primes. Split at h=√Y: the contribution of low orders to Σ 1/(p h_p) in that shell is O_a(1/(√Y log Y)); high orders contribute the same by PNT. Summing shells bounds the entire tail by O_a(Y^−1/2/log Y). Thus N_a is almost surely finite in the model. Natural density convergence follows by restricting to finitely many primes and bounding the tail event among integers m≤X by the mean tail. Each large prime has at most X/(p h_p)+1 hits, and p≤X+a²; after dividing by X the sum of +1 terms tends to zero.

More strongly, the limiting density δ_a(r)=Pr(N_a≥r) satisfies

    lim_(r→∞) log δ_a(r)/(r log r) = −1.

For the upper bound choose Y=exp(4r log r). Large gates have total probability O_a(Y^−1/2/log Y). Small gates are a subset of the Bernoulli events p|m+a²; over this finite set the latter are independent by CRT and have total mean O(log log Y)=O(log r) by Mertens' prime reciprocal bound (or partial summation of PNT). Their r-th factorial moment gives probability ≤(C log r)^r/r!, hence log δ_a(r) ≤ −r log r+r log log r+O_a(r). For the lower bound, use the same fixed B compatible large-prime bank as in section 2, choosing Y to contain at least r such primes, with Y=(1+o(1)) φ(B)r log r (slightly enlarge if necessary). Its joint density is 1/(PH) ≥ exp(−(1+2φ(B)/B+o(1))r log r). Let φ(B)/B→0 as before. This identifies the actual leading tail exponent, rather than an independence approximation for the interacting gate events.

## 4. The finite mean has one deterministic split-prime rail

There is an exact leading correction to the convergent limiting mean, different from the limiting tail:

    (1/X) Σ_(1≤m≤X) N_a(m)
      = µ_a + π_split(X/a²+1)/X + O_a(X^−1/3/log X)
      = µ_a + (1+o(1))/(2a² log X).

Here π_split counts eligible primes p with ε_p=+1. All split primes generate the literal gate at m=a²(p−1), because h_p|p−1 and m≡−a² mod p. This explains a conspicuous finite-window excess, rather than attributing it to randomness. To prove no other large-prime lane contributes at this scale, choose Y=floor(X^(2/3)). For p≤Y, count each progression m mod p h_p with rounding error ≤1: total O(Y/log Y). The missing limiting mean tail beyond Y is O_a(Y^−1/2/log Y). For an active p>Y, let t=(m+a²)/p ≤ (X+a²)/Y = T. Since h_p|p−ε_p and h_p|m, necessarily h_p | ε_p t−a². Unless ε_p=+1 and t=a² (the split rail), it follows that h_p≤T+a². For each h, the number of eligible p>Y with h_p=h is O_a(h/log Y) by the U_(2h) log-mass argument. For each such p, the t values belong to one class mod h and number at most T/h+1. Sum over h≤T+a² to bound all off-rail large-prime incidences by O_a(T²/log Y)=O_a(X^(2/3)/log X). The split rail for p≤Y was included in their progression counts; adding back the full split-prime rail changes the error by O(Y/log Y). Divide throughout by X. Δ is not a square for positive a, so half the coprime residue classes modulo 4Δ split, and fixed-modulus PNT proves the second line. This is a prime-specific actual-integer statement, not merely an averaged CRT model.

## 5. Exact finite controls

71,928 independent positive/sign-and-q modular checks: a=1,2,3, eligible p≤101, 2≤m≤1000, using BigInt recurrence mod p^(d+1) to check q, against the CRT predicate. Sweep m=2..1,000,000 with the actual prime order sieve:
| a | N max | first m | active primes | counts for N=0,1,2,3,4 | mean | partial µ through scan prime ceiling |
|---|---:|---:|---|---|---:|---:|
|1|4|179696|3,7,43,199|819593,166848,12944,591,23|.19460119|.15573759|
|2|4|99480|7,11,17,19|794933,186233,17619,1171,43|.22515623|.21451883|
|3|4|58896|5,7,11,17|897081,93140,9049,694,35|.11346011|.10856838|

For p>9999 in these sweeps there are only 3,10,8 off-rail incidences respectively, versus 38601,10392,4645 split-rail ones. The full split-rail counts are 39210,10995,5254. Subtracting full rail/X from the empirical means leaves the partial µ within .00037 in each case. This tests the actual boundary correction, not a fitted tail.

## 6. Archive routes, and what is not claimed

- [Coprime Pell allocation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coprime-period-banks-and-pell-allocation-simplex.md): mark every prime in the whole return period, not just its endpoint; our compatibility graph allows shared clocks but forbids cross-prime divisibility.
- [Ternary root-bank Helly obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-root-bank-nerve-ternary-circle-and-helly.md): mixed moduli can have false pairwise triangles. Here identical residues reduce all coexistence to gcd(P,H), so the graph nerve truly is flag.
- [CRT remainder-charge sieve moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-remainder-charge-for-summable-sieve-moments.md): pay for actual arithmetic discrepancy rather than full period. Our separate deterministic split rail is forced by the integer t and accounts for the leading empirical excess.

The WSS connection remains Gauss's: depth≥2 at a golden positive q-zero gate iff a WSS prime exists. Our theorem permits simultaneous gates regardless of their base depths, does not prove infinitude of non-WSS/WSS primes, and does not identify other spine rungs with actual guard overlap graphs. It supplies an exact local-to-global prime compatibility theory with a sharp extreme and tail, not the original Fermat/Sierpiński/Riesel conjecture.

## Replay (JavaScript)

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function sieve(N){let sp=new Uint32Array(N+2),ps=[];for(let i=2;i<=N+1;i++){if(!sp[i]){sp[i]=i;ps.push(i)}for(let p of ps){if(p>sp[i]||i*p>N+1)break;sp[i*p]=p;}}return {sp,ps};}
function pow(a,n,p){let r=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)r=r*a%p;return r}
function mm(x,y,p){return [(x[0]*y[0]+x[1]*y[2])%p,(x[0]*y[1]+x[1]*y[3])%p,(x[2]*y[0]+x[3]*y[2])%p,(x[2]*y[1]+x[3]*y[3])%p]}
function mp(x,n,p){let r=[1,0,0,1];for(;n;n=Math.floor(n/2),x=mm(x,x,p))if(n%2)r=mm(r,x,p);return r}
function order(a,p,sp){let e=pow((a*a+4)%p,(p-1)/2,p);let h=p-(e===1?1:-1),n=h,M=[(a*a+1)%p,a%p,a%p,1];while(n>1){let q=sp[n];if(!q)q=n;while(n%q===0)n/=q;while(h%q===0&&mp(M,h/q,p).every((x,i)=>x===(i===0||i===3?1:0)))h/=q;}if(!mp(M,h,p).every((x,i)=>x===(i===0||i===3?1:0)))throw Error("order");return h;}
function scan(a,N,tab){let {sp,ps}=tab,ct=new Uint8Array(N+1),sum=0,edges=0,rows=[];for(let p of ps){if(p>N+a*a||p===2||a*(a*a+4)%p===0)continue;let h=order(a,p,sp),phase=((p-a*a%p)*pow(h%p,p-2,p))%p*h,L=p*h;sum+=1/L;rows.push({p,h,phase,L});for(let m=phase;m<=N;m+=L)ct[m]++}
let max=0,m=0,hist=new Uint32Array(40);for(let i=2;i<=N;i++){hist[ct[i]]++;if(ct[i]>max){max=ct[i];m=i;}}return{a,N,max,m,k:m-1,primes:rows.filter(z=>m%z.L===z.phase).map(z=>[z.p,z.h]),hist:[...hist].filter((x,i)=>x||i<=max),mean:hist.reduce((s,x,i)=>s+x*i,0)/(N-1),expected:sum,rows}}

function bm(x,y,p){return [(x[0]*y[0]+x[1]*y[2])%p,(x[0]*y[1]+x[1]*y[3])%p,(x[2]*y[0]+x[3]*y[2])%p,(x[2]*y[1]+x[3]*y[3])%p]}
function bp(x,n,p){let r=[1n,0n,0n,1n];for(;n;n>>=1,x=bm(x,x,p))if(n&1)r=bm(r,x,p);return r;}
function test(a,rows,maxm){let count=0,gates=0;for(let {p,h,L,phase} of rows.filter(z=>z.p<=101)){let P=BigInt(p),M=[BigInt(a),1n,1n,0n];for(let m=2;m<=maxm;m++){let mod=P,R=bp(M,2*m,mod);let good=R[1]===0n&&R[3]===1n; if(good!==(m%h===0))throw Error("sign");if(good){while(R[1]===0n){mod*=P;R=bp(M,2*m,mod);}let den=mod/P;let left=Number(R[3]-1n<0n?(R[3]-1n+mod)/den:(R[3]-1n)/den),right=Number(R[1]/den);let inv=(b)=>{for(let i=1;i<p;i++)if(b*i%p===1)return i;throw Error("inverse")};let q=(1+(m-1-2*left*inv(a*right%p))*inv(a*a%p))%p;if((q===0)!==(m%L===phase))throw Error(JSON.stringify({a,p,m,q,phase,L}));if(q===0)gates++;}count++;}}return{count,gates}}

const N=1e6, tab=sieve(N+10);
for(let a of [1,2,3]) {
  let r=scan(a,N,tab);
  console.log({...r,rows:undefined});
  console.log(test(a,r.rows,1000));
}
```
