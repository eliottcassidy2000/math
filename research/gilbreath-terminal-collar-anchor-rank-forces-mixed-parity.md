# Anchor rank forces mixed parity in every shallow terminal collar

After [the closed odd two-unit lane](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure), do not tighten that lane's unanchored wheel. Instead retain the whole marked binary collar and test every shallow row. The following is a necessary condition for an actual first failure of either color at arbitrary total toll. It uses an exact prime-prefix rank certificate, not a distribution hypothesis.

On the half-gap tape of consecutive odd primes starting at 3, let d be the depth of a hypothetical first nonbinary left-wall cell of height h≥2. Let s<d be the last earlier wall depth with height 1, let c=d−s, and put ε=h mod 2. For every 0≤e≤s, look at the **terminal** part of row e, columns c through d−e, and let m_e be its number of odd entries. If P is a dyadic width whose first D anchored half-gap bits contain a full-column-rank width-P block matrix in **every** alignment, then for d≥D:

    s≥P, and   2m_e + ε ≥ P−e   for every 0≤e<P.

More generally, if that terminal row-e part differs in r_e positions from a P-periodic binary word (including either constant word), and s−e≥P−1, then

    2r_e + ε + 1 ≥ P−e.

The inequalities can both improve by one in specific endpoint cases; no choice of sign or loss route is required for them.

For the actual primes the replay certifies the following. Every row block is consecutive, and the enumerated phase is the starting index modulo P.

| Width P | Rows per alignment | Minimum rank over all alignments | Sufficient depth D |
|---:|---:|---:|---:|
| 16 | 28 | 16 | 464 |
| 32 | 44 | 32 | 1,440 |
| 64 | 80 | 64 | 5,184 |
| 128 | 152 | 128 | 19,584 |
| 256 | 280 | 256 | 71,936 |
| 512 | 548 | 512 | 281,088 |

For example, at d≥281,088 the part of row 32 inside the terminal band must contain at least **240 odd cells**, and must differ from either constant parity word in at least **239 cells** regardless of the apex color. The same 239 margin holds against every 512-periodic parity word if s≥543. This is true even if the last black depth and the actual origin are unknown.

## Proof: an interior impulse costs at most two aligned block ranks

Write b_i for half-gap parity. Absolute difference is forward difference modulo two. The degree-s Newton polynomial
B(i)=Σ_(j≤s) (Δ^j b)(0) binom(i,j) mod 2 agrees with b at 0≤i<d, since the wall values in rows s+1,…,d−1 are zero. At i=d it differs by ε. A polynomial of degree <P in this basis is P-periodic by Lucas (or Δ^P), so the anchored full rank forces s≥P. This uses the binary-wall condition only up to the hypothetical first failure, not after it.

For each e<P, unfold Δ^e B into width-(P−e) rows, starting at the same phase as c and clipping e columns before each block ends. Every low-row output is calculated entirely inside its corresponding width-P input row. Forward differences are a surjective linear map F₂^P→F₂^(P−e) (solve in succession for the newest bit). Therefore the rank of the clipped anchored observation of Δ^e B is P−e.

On the s−e+1 consecutive inputs c,…,d−e, the polynomial D_e=Δ^e B agrees exactly with row-e parity except possibly at its last value, differing there by ε. It has degree ≤n=s−e. In the coordinate x=i−c, the unique degree-≤n Newton polynomial for a unit impulse at j∈[0,n] is

    I_j(x) = Σ_(k=j)^n binom(k,j)binom(x,k)
           = binom(x,j) binom(x−j−1,n−j)   (mod 2).

For the last identity, factor binom(x,j) and use the alternating partial binomial sum modulo two. It holds at all integer x using generalized binomial coefficients. The last impulse I_n is simply binom(x,n).

To unfold I_j, write x=Pq+u, 0≤u<P. Lucas factors the first binomial into one upper-bit function of q and one lower-bit function of u. For the second binomial, subtracting j+1 introduces at most one borrow boundary in u per block. On each of the at most two resulting intervals the lower-bit factor is fixed and the upper-bit factor depends only on q. Hence one interior impulse has unfolding rank at most two. The endpoint impulse has rank at most one because its second factor is binom(x−n−1,0)=1. Clipping columns does not increase rank. Summing the m_e actual impulses and the ε correction proves the first inequality. For comparison with a P-periodic word, subtract its Newton extension of degree <P, which has unfolding rank at most one. The result stays within degree n if n≥P−1. For either constant word this works for every n≥0. The same impulse bound with r_e gives the second inequality.

## Consequence for actual ancestry

Use the [last-black terminal cone](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) and the [zero-toll divisibility rule](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md). For odd h, the marked row-s parent has even height h+1. If its larger-parent route first reaches h+1 in row e and has zero toll from there through row s, all the row-e entries inside the terminal cone are divisible by h+1. In that case m_e=0 and the rank bound forces e≥P. Thus at d≥281,088 any odd first failure, regardless of its total toll, must arrive at the final even plateau no earlier than row **512**. A long finite prefix supplies a permanent necessary condition for all later depths; it is not a computational claim that the wall was checked to d, and it does not exclude late mixed-parity arrivals.

Archive transfers: [Plotkin blue code / digit degree law](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f), [marked Ferrers splitting-line lattice](https://github.com/eliottcassidy2000/math/commit/ae4e2ec9af10d3b81e886074413d53d1af2cfe88), and [quadratic Pascal pulse counts](https://github.com/eliottcassidy2000/abstract-structures/commit/2c961d4605ece7858f09e3c84f76cbeda4bb06ef). The common operation is to keep the one borrow seam and charge low-rank contributions rather than requiring an exactly periodic collar.

## Exact replay

```js
const run = (widths,rowsList)=>{
const mx=Math.max(...widths.map((p,i)=>p*(rowsList[i]+1))), limit=Math.ceil(30*(mx+100)), C=new Uint8Array(limit), primes=[];
for(let j=3;j*j<limit;j+=2)if(!C[j])for(let k=j*j;k<limit;k+=2*j)C[k]=1;
for(let j=3;j<limit&&primes.length<=mx;j+=2)if(!C[j])primes.push(j);
if(primes.length!==mx+1)throw Error("short sieve");
const bits=primes.slice(1).map((q,i)=>((q-primes[i])/2)&1);
const out=[];
for(let i=0;i<widths.length;i++){const P=widths[i],r=rowsList[i], powers=Array.from({length:P},(_,j)=>1n<<BigInt(j));let lo=P,phase=-1,upper=0;
for(let a=0;a<P;a++){const piv=Array(P).fill(0n);let rank=0;
for(let v=0;v<r;v++){let z=0n;for(let j=0;j<P;j++)if(bits[a+v*P+j])z|=powers[j];
for(let k=P-1;k>=0&&z;k--)if(z & powers[k]){if(piv[k])z^=piv[k];else{piv[k]=z;rank++;break;}}if(rank===P)break;}
if(phase===-1||rank<lo){lo=rank;phase=a;}upper=Math.max(upper,rank);}
out.push([P,r,lo,upper,phase,P*(r+1),primes[P*(r+1)]]);
}
return out;
};
console.log(run([16,32,64,128,256,512],[28,44,80,152,280,548]));
```
