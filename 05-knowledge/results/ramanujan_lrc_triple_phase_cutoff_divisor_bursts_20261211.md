# The finite triple-phase cutoff has arithmetic bursts at k of order D

**PROVED** for the eligible-row mixture of the dyadic speed-one Lonely Runner triple-phase oracle. This is not an LRC bound. Let D=2^s, N_D be the count of eligible rows, and S_D(k) be the probability of k consecutive misses when one eligible row is drawn uniformly and then held fixed.

For either continuous phases or the aligned integer grid and for every fixed t>0:

1. N_D S_D(⌊tD⌋) ≤ D^o(1) on all sufficiently large dyadic boards. Up to additive O(D^−1), this **unnormalized** sum is obtained by two divisor enumerations of O_t(log D) integers each.
2. On D=2^(2n−2) with odd n≥3, exactly τ(4^n+1)−2 rows lie in the j=1 chart of the slow-edge factorization, and all satisfy Dp<1. In particular

       N_D S_D(⌊tD⌋) ≥ (τ(4^n+1)−2)(1−1/D)^⌊tD⌋
                        ≥ (2^τ(n)−2)(1−1/D)^⌊tD⌋.

   Here τ is the number of positive divisors. Taking n to be the product of the first m odd primes makes this lower bound grow as at least (2^(2^m)−2)(e^(−t)+o(1)). These boards all satisfy D≡1 mod 5. Thus neither the row-count normalization N_D S_D nor the normalization D S_D has a finite universal scaling limit at k≈D, even on the congruence class containing the slowest rows.

## Two divisor ledgers give the all-board upper bound

Use [Riemann's slow-edge coordinates and rate formula](riemann_lrc_slowest_triple_phase_cutoff_20261211.md). For an eligible row with odd multiplier m and even inverse address d<D, write Q=2D+1, r=(md+D)/Q, e=D−d, j=(m−2r+1)/2. Then r,e are even and at least 2, j≥1, and the number T of available triple windows satisfies r/2≤T≤r. The two probabilities are p_real=Te/D² and p_grid=T(e−1/2)/D². The reciprocal identity implies

    D/(re) = 1/j + 1/(2je) + (1−1/(2j))/r
            ≤ (9/4)/min(r,j).

Since e−1/2≥3e/4, this gives Dp≥min(r,j)/6 even on the grid. At k=⌊tD⌋, discard rows with both r,j>A=⌈24 log D/t⌉: each has miss weight at most D^−2, and there are at most D rows. For every remaining row, one of the following labeled reconstructions applies:

- r≤A: enumerate m among divisors of rQ−D and put d=(rQ−D)/m.
- j≤A: enumerate m among divisors of 2jQ−1 and put e=((2jQ−1)/m−1)/2, d=D−e.

Keep the inherited parity, positivity, range and inverse tests, and deduplicate by multiplier m. Both enumerations use integers O_t(D log D). The elementary uniform estimate τ(M)=M^o(1) bounds all the kept rows by D^o(1). The reconstruction is an identity with a controlled discarded weight, not a conjectured limit for the divisors. The fixed-rate version of these two ledgers also explains the separate longer-clock comparison at k≥aD log D; here k/D is fixed, so counting the actual packet cannot be dropped.

## The entire j=1 chart on square boards

The inherited equation is (2r+1)(2e+1)=4D+1 at j=1, with m=2r+1. On D=2^(2n−2), the right side is 4^n+1=(2^n)²+1. Every prime dividing it is 1 mod 4 (−1 is a square modulo that odd prime). Thus every nontrivial proper ordered divisor m yields even r,e≥2. Both factors are at least 5 and at most (4D+1)/5<D for D>1. In particular m<D and 0<d=D−e<D; also m is coprime to Q because it divides 2Q−1. Substituting the product equation gives md=rQ−D, the correct dyadic inverse relation. Conversely every j=1 row is obtained. This proves the exact count.

The reciprocal identity at j=1 gives re<D, so Dp≤re/D<1 in either convention. For the count lower bound, for each odd d₀|n choose a prime of order 2d₀ for base 4, using [Zsigmondy's theorem](https://zenodo.org/records/2131326) on 4^(2d₀)−1 (d₀=1 uses 5 directly). The primes are distinct by order and each divides 4^n+1 because n/d₀ is odd. Thus at least 2^τ(n) divisors exist. For an elementary but weaker growing subsequence, take n=3^a and repeatedly factor u³+1=(u+1)(u²−u+1), starting with u=4. The newly extracted factor has gcd 1 with the preceding product: the gcd divides 3, whereas u+1≡2 mod 3. This alone produces 2^(a+1) distinct divisors from pairwise coprime factors.

## Archive bridge and scope

[Session S223](../../00-navigation/S223.md) turned two root-word lengths into generalized Fermat factors, while retaining the full state to decide whether a continuation was legal. Here the factorization also loses information unless the j-label, parity, endpoint convention and actual inverse address are retained. On the square j=1 board those side constraints hold for **every nontrivial proper divisor**, turning a previous extremal construction into a count of physical rows. This does not identify the Collatz ROOT or square-sum graph with the phase oracle. For the primary cyclotomic comparison I checked [Glasby–Lübeck–Niemeyer–Praeger, Lemma 2.1 and proof](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/770F320F7419E0E8494A7D109AC2D9C9/S1446788715000269a.pdf/primitive_prime_divisors_and_the_mathbfnth_cyclotomic_polynomial.pdf#page=4), where the primitive order separates the labels. Here this gives packet multiplicity, not just one extremal row.

The earlier continuum 4 log(k)/k tail has a different order of limits. At k≈D the formula above does not fix an averaged value over the board exponent s, and the presence of a large j=1 packet does not prove that it dominates all other packets.

## Exact replay

12,463 eligible rows through D=2^16, checking the rate cap, the two-ledger reconstruction at A=5, and the j=1 parity-filtered census; 114 additional constructed rows on the elementary n=3^a subsequence.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function inv(a,q){let b=q,x=1n,y=0n;while(b){let k=a/b;[a,b]=[b,a%b];[x,y]=[y,x-k*y];}return a===1n?(x%q+q)%q:0n}
const abs=x=>x<0n?-x:x,min=(a,b)=>a<b?a:b;
function row(D,m){
 const Q=2n*D+1n, i=inv(m,Q), d=(2n*D*D*i)%Q;
 if(!i||d===0n||d>=D||(d&1n))return;
 const r=(m*d+D)/Q,e=D-d,j=(m-2n*r+1n)/2n;
 const T=r-2n*BigInt(abs(m-(D-r))<r);
 if(T<=0n||m*(2n*e+1n)!==2n*j*Q-1n)throw Error('coordinates');
 if(6n*T*(2n*e-1n)<2n*D*min(r,j))throw Error('rate bound');
 return {d,r,e,j,T};
}
function divs(n){const z=[];for(let d=1n;d*d<=n;d++)if(n%d===0n){z.push(d);if(d*d<n)z.push(n/d)}return z}
let rows=0, j1=0;
for(let s=3n;s<=16n;s++){
 const D=1n<<s,Q=2n*D+1n, all1=new Set(),small=new Set(), predicted=new Set();
 for(let m=1n;m<D;m+=2n){const R=row(D,m);if(!R)continue;rows++;
 if(R.j===1n)all1.add(m);if(min(R.r,R.j)<=5n)small.add(m);}
 for(let a=1n;a<=5n;a++){
  for(const m of divs(2n*a*Q-1n).concat(divs(a*Q-D))){
   if(m%2n===0n||m>=D)continue;
   const R=row(D,m);if(R&&min(R.r,R.j)<=5n)predicted.add(m);
  }
 }
 if(small.size!==predicted.size||[...small].some(m=>!predicted.has(m)))throw Error('two ledgers');
 const exact=divs(4n*D+1n).filter(m=>m>1n&&m<4n*D+1n&&m%4n===1n);
 if(exact.length!==all1.size||exact.some(m=>!all1.has(m)))throw Error('j=1 divisors');
 j1+=exact.length;
}
let constructed=0;
for(let l=1;l<=5;l++){
 const n=3n**BigInt(l),D=1n<<(2n*n-2n),N=4n*D+1n;
 let factors=[5n], ds=[1n], u=4n;
 for(let i=0;i<l;i++){const f=u*u-u+1n;if(factors.some(p=>gcd(p,f)!==1n))throw Error('coprime');factors.push(f);u=u**3n;}
 for(const f of factors)ds=ds.concat(ds.map(a=>a*f));
 for(const m of ds)if(m!==1n&&m!==N){const R=row(D,m);if(!R||R.j!==1n||R.T*R.e>=D)throw Error('slow family');constructed++;}
}
console.log({rows,j1,constructed});
```
