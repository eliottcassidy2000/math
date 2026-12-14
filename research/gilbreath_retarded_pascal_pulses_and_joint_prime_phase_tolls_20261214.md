# One retarded Pascal pulse per marked step; shared support across prime phases

## Statement

For an n-gap wall path with r right-end deletions and H odd skipped siblings, the initial prime-ending labels, through index n−r−1, are the XOR of **at most H+r+1 moving Lucas columns**, each shifted by a number in [1,r+1] from n. This provides:

1. A rank ceiling **2(r+H+1)** on any dyadic-width rectangle of these labels. The existing rank-1023 witness on the first 1024² labels therefore excludes **all** paths with r+H≤510 at every n≥1,049,086. More finely, for a specified r one only needs n≥1,048,576+r.
2. A common-support test across multiple residue phases. From the first 65,536 odd-prime labels, every route to one of the newest 32 gaps has at least **479** odd skipped siblings at every n≥65,567. Using 131,072 labels raises this to **991**, valid at n≥131,103. These are permanent lower bounds on the full-trip toll, not estimates for the moving middle or growing gap heights.

The rank argument strengthens [Erdős's permanent rank test](https://github.com/eliottcassidy2000/math/blob/036d00321d12833b9ad2ddad41b98f42a825df0f/research/gilbreath_terminal_band_prime_label_rank_permanent_deadlines_20261214.md). The support test uses [Riemann's window orientation](https://github.com/eliottcassidy2000/math/blob/90f20a376d4f974e224314245d11cc6fcb11920d/research/gilbreath_terminal_finite_prefix_uniform_budget_certificate_20261214.md) but reads the union of supports rather than testing a single phase.

## Exact path synthesis

Index odd primes from p₀=3, let b_i=(p_i−1)/2 mod 2, and let c be the binary lower Pascal transform of reversed b through endpoint n. On the backward path put e=n−v and k=v−l at interval [l,v] of gap indices. Every step decreases k by one. A left-end deletion has skipped-sibling parity (Δ^e c)_k, with Δ=1+S and S the advancing shift. A right-end deletion instead increases e by one for the next level.

For integers j≥0 and e≥1 define A(j,e) at coefficient index i≤j as binom(j−i+e−1,e−1) mod 2, and 0 for i>j. Pascal gives Δ^e A(j,e)=δ_j, so Δ^f A(j,e) is supported in [j−(f−e),j] whenever f≥e. Also A(j,e)_j=1.

Synthesize c from k=n down to zero. At k=n start with c_n copies (zero or one) of A(n,1). At each actual *left* step at k issue A(k,e) exactly when the skipped parity is odd. At each *right* step issue A(k,e+1) if needed to match the actual bit c_k. To see the left rule, an earlier left emission at j>k has incurred at least one left step between (inclusive of j, exclusive of k), while an earlier right emission has already paid for the jump in e by using the post-turn exponent. In both cases, at the current left step the growth of e since issuance is at most j−k−1. The earlier pulse contributes zero to (Δ^e c)_k. Thus the newly required correction bit at k is exactly that observed skipped parity. The initial pulse has the same noninterference bound because the traversal starts at n−1, and any exponent growth happens only on actual steps. Finally issue A(0,1) if needed at index zero. This uses at most H+r+2 pulses and matches all bits of c.

Now lower Pascal inversion of each A(j,e) at index k≥e is exactly binom(k−e,j) mod 2. Indeed summing against binom(k,i) takes the coefficient of x^j in (1+x)^k/(1−x)^e over F₂, equal to (1+x)^(k−e). At inverse index k=n−i the first pulse A(n,1) contributes zero for every i under consideration, saving a column. Thus the recorded labels are an XOR of at most H+r+1 terms of the form

`b_i: 1[j is a submask of n−e−i], 1≤e≤r+1.`

## Two ways to read the same columns

**Rank.** With rectangle indices i=Bx+y and B dyadic, any one shift n−e splits across at most two cases of the borrow from y. In each case its Lucas submask test separates into a product of a function of x and a function of y, giving rank at most two. XOR adds ranks. The witness rank 1023 exceeds 2(510+1)=1022. For n≥1,048,576+r the first 1024² labels lie within range.

**Union of phase supports.** Let P,M be powers of two, r<P, and n≥2PM+r. Among the P phases a mod P, there is a contiguous block of at least q=ceil((P−r)/2) phases with a common value of floor((n−a−e)/P) for all those phases and all e in [1,r+1]. Indeed if s=n mod P≥r, take the larger of [0,s−r−1] and [s,P−1], of total cardinality P−r. If s<r, [s,P+s−r−1] has size P−r. Choose q phases in the selected block. On i=a+Pt for t=0,…,2M−1, the high argument is h−t for one common h. Among these 2M arguments is a full aligned block of M. On this block the low log₂M bits of the high argument run backwards, and their remaining high bits are fixed. Each Lucas term therefore contributes to at most **one** backward Pascal coefficient on the block, the very same coefficient in every retained phase in which its gates remain active. It costs one even if it appears in q separate phase transforms. The union, not the sum, of their supports is at most H+r+1.

Compute U as the minimum union size over all contiguous q phase blocks and all common M-windows of the length-2M phase tapes, using precisely the first 2PM prime labels. Then H≥U−r−1 at each n≥2PM+r. Negatives can be replaced by zero.

| P | M | r | q | U | odd toll at least |
|---:|---:|---:|---:|---:|---:|
| 64 | 512 | 31 | 17 | 511 | 479 |
| 64 | 1024 | 31 | 17 | 1023 | 991 |
| 32 | 1024 | 15 | 9 | 1014 | 998 |
| 128 | 512 | 63 | 33 | 512 | 448 |
| 64 | 1024 | 23 | 21 | 1023 | 999 |

The certificate leaves the positive even toll aside. [Weil's parity barrier](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md) explains why this partial exclusion cannot simply be promoted to a parity-only wall proof.

## Exact prime replay

```js
function unionCert(P,M,r){
 const q=Math.ceil((P-r)/2),maxP=5000000,sieve=new Uint8Array(maxP>>1),bits=[];
 for(let p=3;p*p<maxP;p+=2)if(!sieve[p>>1])for(let j=p*p;j<maxP;j+=2*p)sieve[j>>1]=1;
 for(let p=3;p<maxP&&bits.length<2*P*M;p+=2)if(!sieve[p>>1])bits.push((p>>1)&1);
 if(bits.length<2*P*M)throw Error("short sieve");
 const mask=(1n<<BigInt(M))-1n, cols=[];
 const shifts=[];for(let j=1;j<M;j*=2)shifts.push(BigInt(j));
 for(let a=0;a<P;a++){let x=0n;cols[a]=[];
   for(let t=0;t<2*M;t++){x=((x<<1n)|BigInt(bits[a+P*t]))&mask;
     if(t>=M-1){let c=x;for(let d of shifts)c=(c^(c<<d))&mask;cols[a].push(c)}
   }
 }
 const pop=new Uint8Array(65536);for(let i=1;i<65536;i++)pop[i]=pop[i>>1]+(i&1);
 let W=M,min=[0,0];
 for(let at=0;at<=P-q;at++)for(let w=0;w<=M;w++){
   let x=0n;for(let a=at;a<at+q;a++)x|=cols[a][w];let cnt=0;
   while(x){cnt+=pop[Number(x&65535n)];x>>=16n;}
   if(cnt<W){W=cnt;min=[at,w]}
 }
 return [P,M,r,q,W,min,W-r-1];
}
for (const z of [[64,512,31],[64,1024,31],[32,1024,15],[128,512,63],[64,1024,23]]) console.log(unionCert(...z));
```
