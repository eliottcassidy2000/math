# One transitive deletion misses at least 1−log 2 of all odd targets

**Proved for tournaments that become transitive after deleting one marked vertex.** For every real interval J contained in [2^(n−1),2^n), the number of distinct Hamilton-path counts from this family in J is at most

    (log 2)|J|/2 + O(2^(n/2)),

with an absolute uniform constant. Consequently the upper density relative to odd integers, up to X, is at most log 2. On every dyadic shell at least 30.68% of its odd targets are absent asymptotically. This does not settle [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), nor does it claim an exact missing fraction or a lower bound for missing primes specifically.

## Two marked shores

Order the deletion vertices increasingly, so earlier vertices beat later ones. Write b_i=1 when vertex i beats the mark. Strip initial 1s (each is a universal source) and final 0s (each is a universal sink). Unless the count is 1, the remaining word has k≥2 bits with b_1=0, b_k=1; its tournament is strong. Trimming preserves the count, because each removed singleton is forced at the corresponding end.

A Hamilton path is determined by the subset before the mark. When maximum-before j is less than minimum-after i, this subset is a prefix. There are D=1+#adjacent 01 such compatible prefixes, including the possible empty/full prefix: count 10 transitions after adjoining a virtual 1 and 0. When i<j, the endpoints require b_i=0,b_j=1, and the j−i−1 intermediate positions are free. Therefore

    H = D + sum_{i<j} (1−b_i)b_j 2^(j−i−1).

Define L=sum_i (1−b_i)2^(1−i) and R=sum_j b_j 2^(j−k). Both belong to [1,2). The product 2^(k−2) LR is the same sum but with all ordered pairs; the spurious portion i>j has total weight at most k/2 and i=j contributes zero. Since D≤k+1, H/2^k= LR/4+O(k 2^(−k)).

For uniform interior bits take m=floor(k/2), truncate L to the first m bits and R to the last m bits. These are independent dyadic grids in [1,2), each with mesh 2^(1−m), because they use disjoint sets of free bits. Add independent uniform within-grid jitters: this couples H/2^k to Z=UV/4, for independent uniform U,V on [1,2], with error O(2^(−k/2)). Since Z has bounded density, interval masses have the same uniform error. Integrating over the hyperbola uv=4t gives the density f(t)=4 log(4t) for 1/4≤t≤1/2 and 4 log(1/t) for 1/2≤t≤1, zero outside.

## The two rungs cancel the phase

There is at most one path per subset, so H≤2^k, strictly since the first bit is zero and the last bit is one (the prefix consisting of the first vertex is forbidden). The extreme pair i=1,j=k and D≥1 give H≥1+2^(k−2). So only k=n and n+1 contribute to shell n.

Reversing the order and complementing the bits produces the converse tournament, with the same count. Each word orbit thus contributes at most one distinct count. The fixed words are at most 2^ceil(k/2), so halving raw counts is valid with error O(2^(k/2)). Multiply each of the two densities by its orbit-weight 2^(k−3)/2^k=1/8. At physical count x in J put t=x/2^n. The two rungs have combined intensity

    (f(t)+f(t/2))/8
      = (log(1/t)+log(2t))/2
      = (log 2)/2.

Integrate and add the coupling and fixed-orbit errors. Summing the complete shells and the final partial shell gives the claimed global relative upper density. The bound deliberately counts different orbits at the same count separately. The two-rung cancellation, not a fitted histogram, is why the coefficient is constant across the shell.

## Exact checks and the next missing move

Independent spanning-path DP checks all 1,022 words through nine deletion vertices against the formula. A streamed exact word scan (both eligible widths) gives these sample counts; orbit representatives are counted separately from distinct heights.

| n | odd targets | contributing word orbits | distinct heights |
|---:|---:|---:|---:|
|15|8192|5703|4115|
|16|16384|11395|8204|
|17|32768|22777|16386|
|18|65536|45497|32613|
|19|131072|90961|65426|

The near-one-half empirical distinct fraction is not a proved limit. The result applies to all contact choices, not just to commutative append operations or to the previously tested reverse-arc masks. The tower lesson is that retaining two coarse shores yields a tight *orbit supply* law even while the map to exact counts still collapses many of those orbits. To escape this bound start with a nontransitive deletion, a second mark, or a genuine change of carrier. The physical [serial shared-root law](https://github.com/eliottcassidy2000/math/blob/1c233a9a9b0b3b38943d95b5b6ec3af4bd767d10/research/hadamard-chan-pak-serial-carry-and-prime151.md) and [Gauss's finite comparison](https://github.com/eliottcassidy2000/math/blob/34285b7168efe3c54dbaaabfda141828e15f1418/research/weil-chan-pak-anchor-chain-prime-sevenfold-census-65536.md) give two distinct ways beyond the one-mark carrier.

Replay in JavaScript:
```js
function fast(k,w){let z=0,h=1,prev=1;for(let j=k-1;j>=0;j--){let b=w>>j&1;if(b)h+=z+1-prev;z=2*z+1-b;prev=b;}return h}
function dp(k,w){const n=k+1,N=1<<n,v=n-1,A=Array(n).fill(0);for(let i=0;i<k;i++){for(let j=i+1;j<k;j++)A[i]|=1<<j;if((w>>(k-1-i))&1)A[i]|=1<<v;else A[v]|=1<<i;}const a=new Int32Array(N*n);for(let i=0;i<n;i++)a[(1<<i)*n+i]=1;let h=0;for(let m=1;m<N;m++)for(let u=0;u<n;u++){let x=a[m*n+u];if(!x)continue;if(m===N-1){h+=x;continue}for(let p=A[u]&~m;p;p&=p-1){let l=p&-p;a[(m|l)*n+31-Math.clz32(l)]+=x;}}return h}
let checks=0;for(let k=1;k<=9;k++)for(let w=0;w<(1<<k);w++,checks++)if(dp(k,w)!==fast(k,w))throw Error(k+" "+w);console.log(checks)
for(let n=7;n<=19;n++){
  const lo=2**(n-1),hi=2**n,values=new Set;
  let orbits=0;
  for(const k of [n,n+1])for(let m=0;m<2**(k-2);m++){
    const w=2*m+1,h=fast(k,w);if(h<lo||h>=hi)continue;
    let r=0;for(let j=0;j<k;j++)r=(r<<1)|(1-(w>>j&1));
    if(w<=r){orbits++;values.add(h);}
  }
  console.log(n,hi/4,orbits,values.size);
}
```
