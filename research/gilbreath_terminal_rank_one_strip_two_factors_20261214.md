# One discarded column strip halves the terminal-rank charge per bad step

Let r be the number of allowed right deletions in a wall-to-terminal-band path and H its odd-sibling budget, and write K=r+H. On a dyadic-width B prime-ending rectangle of the first AB labels, let R_B be its F₂ rank. Set P to any power of two with r+1≤P≤B. **At every endpoint n≥AB−1+P, the existence of such a path implies**
```
R_B ≤ 2K+1+P.
```
One can take the minimum of this bound and the earlier 4K+1. The gain is largest for narrow terminal strips with a substantial toll budget. This is a permanent finite certificate, not an estimate of rank on arbitrarily large prime rectangles.

## A common column strip for all periodic cutoffs

Use [Gauss's cut-after-the-bad-step decomposition](https://github.com/eliottcassidy2000/math/blob/2aaf26a8c28837f5a23e24a334abf26d522dafd0/research/gilbreath_terminal_rank_cut_after_bad_step_20261214.md): the reverse Pascal word is one full P-periodic template plus at most K truncated P-periodic prefixes, plus a correction at index zero. The full template contributes zero on all reads k≥P, while the singleton correction gives a constant and costs at most rank one.

For a truncated template at source cutoff T=Pq+t, write the read address k=n−i=Pu+b. [The periodic-prefix identity](https://github.com/eliottcassidy2000/math/blob/036d00321d12833b9ad2ddad41b98f42a825df0f/research/gilbreath_terminal_band_prime_label_rank_permanent_deadlines_20261214.md) gives
```
A(b) binom(u−1,q) + C(b) binom(u−1,q−1)   (mod 2).
```
Here A,C use the low bits b only. Put M=B/P, a power of two. The high-address masks of q and q−1, after discarding their log₂ M low bits, agree unless q≡0 mod M. If they agree, the two terms have a common row factor within each borrow case of the subtraction (n−P)−i at width B. More explicitly i=Bx+y, so the top bits of u−1=⌊((n−P)−i)/P⌋ depend only on x and that one borrow bit, while its low bits and b depend only on y. Absorbing the borrow indicator into the column factor gives at most two outer products for the entire prefix.

If q≡0 mod M and q>0, the low bits of q−1 are all ones. That exceptional term can only be present when u−1≡M−1 mod M. This is the same strip of P columns for **every** cutoff:
```
((n−P)−y) mod B ∈ [B−P,B−1].
```
If q=0 the q−1 term vanishes outright. Delete that single shared strip from the rectangle. On the retained columns every truncated template has rank at most two. Hence their sum plus the constant has rank at most 2K+1, and restoring the P omitted columns raises rank by at most P. No need to predict the actual endpoint's borrow from the early primes.

## Verified rank and a permanent budget table

The first 4,194,304 odd primes, ending at 71,378,603, give a 2048×2048 mod-4 label rectangle of rank 2047 over F₂. These examples use that one matrix at all later endpoints:

| Newest gaps in band | P | Sufficient endpoint n | Minimum integer toll |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 4,194,304 | 1,023 |
| 32 | 32 | 4,194,335 | 976 |
| 128 | 128 | 4,194,431 | 832 |
| 512 | 512 | 4,194,815 | 256 |

For example at r=31, H=975, the ceiling is 2045, strictly below 2047. These are sufficient lower bounds for every later endpoint, not numerical scans of those endpoints. This improves the permanent test for growing height at fixed narrow band, but still only by a fixed finite amount. It is complementary to [the almost-all growing shallow band](https://github.com/eliottcassidy2000/math/blob/c4f3fc143e4734d5db7ddb02baf1880fb5701872/research/gilbreath_almost_all_terminal_shallow_toll_growing_band_20261214.md), which grows both quantities at the cost of a density-zero exceptional set.

**Archive dictionary:** keep the shared coordinate cut before summing local comparison ranks, as in the [perpendicular seam of marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md). The discarded strip is a rank expense paid once, not a separate payment at each endpoint cutoff.

## Replay

```js
function rankPrime(B,lim){
 const s=new Uint8Array((lim>>1)+1),p=[];
 for(let q=3;q*q<=lim;q+=2)if(!s[q>>1])
  for(let j=q*q;j<=lim;j+=2*q)s[j>>1]=1;
 for(let j=3;j<=lim&&p.length<B*B;j+=2)if(!s[j>>1])p.push(j);
 if(p.length!==B*B)throw Error("short sieve");
 let rank=0;
 const piv=Array(B).fill(0n),bit=Array.from({length:B},(_,j)=>1n<<BigInt(j));
 for(let x=0;x<B;x++){
  let row=0n;
  for(let y=0;y<B;y++)if((p[B*x+y]>>1)&1)row|=bit[y];
  for(let y=B-1;y>=0&&row;y--)if(row&bit[y]){
   if(!piv[y]){piv[y]=row;rank++;break;}
   row^=piv[y];
  }
 }
 return {B,rank,last:p.at(-1)};
}
const z=rankPrime(2048,72000000);if(z.rank!==2047||z.last!==71378603)throw Error('prime-rank census');
function checkCuts(){
 let seed=751823;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
 let tests=0;
 for(const B of [4,8,16,32])for(let P=1;P<=B;P*=2)for(let it=0;it<60;it++){
  const h=7,n=B*h-1+P+rnd(2*B),T=rnd(n+1),f=Array.from({length:P},()=>rnd(7)<3?1:0);
  const c=Array.from({length:n+1},(_,i)=>i<=T?f[i%P]:0);
  const b=c.slice();for(let k=1;k<=n;k*=2)for(let i=0;i<=n;i++)if(i&k)b[i]^=b[i-k];
  const keep=y=>(n-P-y+B)%B<B-P, piv=Array(B).fill(0n);let rk=0;
  for(let x=0;x<h;x++){
   let u=0n;
   for(let y=0;y<B;y++)if(keep(y)&&b[n-B*x-y])u|=1n<<BigInt(y);
   for(let y=B-1;y>=0&&u;y--)if(u&(1n<<BigInt(y))){
    if(!piv[y]){piv[y]=u;rk++;break;}u^=piv[y];
   }
  }
  if(rk>2)throw Error([B,P,n,T,f,rk]);
  tests++;
 }
 return tests;
}
if(checkCuts()!==1080)throw Error('cut census');
```
