# Prime-color endpoint spectrum of terminal Gilbreath parities

This takes [the dyadic terminal fringe law](https://github.com/eliottcassidy2000/math/blob/c22bc8fd43e4e3ac482d6ca9c987a1d9184fd14f/research/weil-gilbreath-terminal-fringe-biased-dyadic-law.md) from half-gap parities to prime residue colors. The character identities below hold on the actual consecutive primes without a model. Only the optional chi-square formula assumes independent colors.

Let p_0,p_1,… be the consecutive odd primes, color p_i by b_i=(p_i−1)/2 mod 2, and let x_j=b_j XOR b_(j+1). This is exactly the parity of the j-th half-gap. Start indexing from the left for the left Pascal diagonal; for the right terminal fringe reverse the edges and endpoint colors. One individual driver at depth i is the XOR of b_j for j a binary submask of i+1, since applying (1+shift)^i to an adjacent XOR gives (1+shift)^(i+1). In particular the driver at depth 2^s−1 is exactly b_0 XOR b_(2^s), not a product over a large set of independent half-gap bits. [Littlewood's prime driver census](https://github.com/eliottcassidy2000/math/blob/b304869ba6ad3ee30c5c25ab31e2e402a5a01be1/research/littlewood-gilbreath-pascal-driver-runs-through-30-million.md) is a count on this diagonal.

## All characters at aligned terminal depth

Write n=mK with K a power of two, and use n half-gaps. By the aligned factorization, a character of the final K fringe parities becomes a mask W on the K low addresses after invertible Pascal relabeling; any W occurs. The selected edges are precisely all hK+j with h a submask of m−1 and j in W. Define L=2^popcount(m−1), R=L/2^v₂(m), and let r(W) count the runs of ones in W as an ordinary length-K string. Let I(W)=1 if both ends of W are 1 and 0 otherwise.

The set of high addresses is a union of R contiguous runs: its last v₂(m) binary digits may vary freely, and the following digit of m−1 is zero. Within each selected block there are r(W) edge runs; across a boundary between selected consecutive blocks exactly one run joins if I(W)=1. There are L−R such boundaries. Finally the adjacent-color XOR telescopes along each connected edge run, keeping its two endpoints, and different runs have disjoint endpoints. Thus the **exact number of prime colors** in the character is

    2[L r(W) − (L−R) I(W)].

This determines the named sites too, not just their count. If m is even, the unique smallest nonempty color support is the final fringe bit (W all ones), with 2R=2^popcount(m) colors. Every other nonzero character has at least 2L colors. At dyadic n, that is a two-color apex and a 2m-color minimum for every other character. At odd m, every single run ties for smallest support and R=L. No probabilistic decorrelation of these colors is implied.

## Exact independent-color comparison

If the colors, rather than the half-gap parities, were i.i.d. with sign mean λ, square the Fourier coefficients and sum them to get chi-square divergence from uniform. For r≥0 there are binom(K+1,2r) words with r runs and binom(K−1,2r−2) of those with both endpoints 1. Therefore the exact sum including the constant coefficient is

    1+χ² = Σ_r [binom(K+1,2r)−binom(K−1,2r−2)] λ^(4Lr)
            + Σ_r binom(K−1,2r−2) λ^(4[Lr−(L−R)]).

Omit zero-coefficient summands before evaluating the exponent. In particular for dyadic n and fixed K, the one apex mode has squared bias λ⁴ while all other nonconstant modes have combined squared bias at most (2^K−2)|λ|^(4m). This is very different from starting with independent half-gap bits; conditioning the first color of the row to be fixed also changes the toy law (remove one factor λ in characters containing it). The statement for real primes is only the endpoint reduction.

The 21 dyadic left drivers whose last prime is ≤30,000,000 are 101110110100011000011, listed from n=1. This finite check makes no claim about the distribution of prime colors at dyadic indices.

Three archive connections: [Parseval on the named Pascal space](https://github.com/eliottcassidy2000/math/blob/3b2312bcf1959d37c4dc949c3a6e6356b91d0bd7/research/riemann-gilbreath-terminal-pool-square-root-tv.md) gives the right sum to estimate; [the prime-skip wheel shadow](https://github.com/eliottcassidy2000/math/blob/7559d8d04a853ef2ff62f04176dc9aff7f8f11e3/research/lagrange-gilbreath-all-eighty-two-skip-offsets-wheel19.md) warns that visible gap offsets alone do not recover adjacency; [the ring boundary moment](https://github.com/eliottcassidy2000/math/blob/051252168dc3aba68147f6193fb52f396eaf91ee/research/weil-ferromagnetic-ring-distance-and-two-tree-mixture.md) uses a different edge-to-endpoint expansion in which odd-incidence sites also determine what survives. The next check on actual primes is to separate the single low-order driver from the remaining higher-order boundary characters rather than fit one mixing rate.

## Integer mask and sieve replay

```js
const pop=x=>{let s=0;for(;x;x>>=1)s+=x&1;return s;};
let tests=0;
for(let K=1;K<=16;K*=2)for(let m=1;m<=32;m++){
 const h=m-1,L=2**pop(h);let low=0;while((m>>(low))%2===0)low++;
 const R=L/(2**low);
 for(let W=1;W<1<<K;W+=1+Math.floor((1<<K)/937)){
   let cnt=0,runs=0,last=0;
   for(let j=0;j<m*K;j++){const e=((j/K|0)&h)===(j/K|0)?(W>>(j%K))&1:0;cnt+=e!==last;last=e;}
   cnt+=last;last=0;
   for(let j=0;j<K;j++){const a=W>>j&1;runs+=a&&!last?1:0;last=a;}
   const join=(W&1)&&((W>>(K-1))&1);
   if(cnt!==2*(L*runs-(L-R)*join))throw Error("boundary size");
   tests++;
 }
}
const n=30000000,w=new Uint8Array(n+1),colors=[];
for(let p=2;p<=n;p++)if(!w[p]){
 if(p>2)colors.push((p>>1)&1);
 for(let j=p*p;j<=n;j+=p)w[j]=1;
}
let bits='';
for(let i=1;i<colors.length;i*=2)bits+=(colors[0]^colors[i]);
console.log({tests,bits,levels:bits.length});
```
