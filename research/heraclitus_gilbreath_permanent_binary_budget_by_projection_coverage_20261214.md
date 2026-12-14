# Fixed prime blocks certify permanent binary budgets by low-address coverage

This strengthens the *finite-prefix information* in [Riemann's divergence proof](https://github.com/eliottcassidy2000/math/blob/346632633e1545853ef0d8e2ba933662ceab3b5d/research/gilbreath_reverse_pascal_prime_driver_binary_mass_diverges_20261214.md), using the aligned-block restriction also exploited by the [terminal Lucas antichain](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md). Here the observer is the *entire* right edge and the certificate covers **every nonzero projected address**, simultaneously. The longest computed certificate uses the first **499,111** odd-prime labels, through **7,354,891**. It proves that at **every** later endpoint, each nonzero residue modulo **16,384** contains a paid driver index. In particular at least **16,383** even interior drivers are 2 mod 4, worth at least **32,766** units in the binary suffix-mass test. No later prime values are needed for this floor. This does not prove local suffix dominance or upper-bound future gaps.

## Exact coverage principle

Let b_i=(q_i-1)/2 mod 2, where q_0=3. At endpoint q_N write c_k=⊕_{j⊆k} b_{N-j}, 0≤k≤N. The interior right edge at row k−1 has driver 2 mod 4 exactly when c_k=1, for 1≤k≤N. This follows from reducing every half-gap fold modulo two. By Pascal involution, b_{N-j}=⊕_{k⊆j} c_k.

Fix M=2^r. For an aligned address block j=MH+u, 0≤u<M, Pascal inversion on the block gives its local coefficient by low address:
```
v_H(s) = XOR over high h submask of H of c_(Mh+s),  0 ≤ s < M.
```
Indeed k⊆j separates into independent high and low submask conditions. If v_H(s)=1 for any aligned block, at least one actual c_k=1 lies in the residue class s mod M. A nonzero s is never paid by c_0. Also, a collection of witnessed s values is *simultaneous* because different s values cannot use the same k. The small-block locations may differ by s.

A forward prime-label block ending at index i becomes an aligned address block exactly when i≡N mod M. Thus, for each possible phase i mod M, take the OR of the local coefficient supports across **all** length-M blocks ending at that phase. When these M unions all cover the nonzero masks, the stated lower bound holds for all future endpoints. For a cutoff dropping the first T driver indices, one may still count all certified nonzero residues whose smallest positive representative exceeds T; in particular at least max(0,M−1−T) drivers survive when 0≤T<M. That latter observation is not a moving near-wall suffix bound.

## Replay and thresholds

Number of odd-prime labels needed for first full coverage, with the last prime:

| M | Labels | Last prime |
|---:|---:|---:|
| 64 | 966 | 7,607 |
| 128 | 2,111 | 18,439 |
| 256 | 4,352 | 41,617 |
| 512 | 10,217 | 107,243 |
| 1,024 | 19,965 | 224,309 |
| 2,048 | 47,430 | 577,937 |
| 4,096 | 135,600 | 1,807,577 |
| 8,192 | 225,260 | 3,126,323 |
| 16,384 | 499,111 | 7,354,891 |

The sieve enumerates all odd primes up to ten million. Bit 0 of the rolling window is the newest label. Each transform stage sends only the low half of a mask dimension to the high half; OR, not XOR, combines distinct windows. This code does not need an integer difference triangle.

```js
const limit=10000000,C=new Uint8Array(limit+1),P=[];
for(let p=2;p<=limit;p++)if(!C[p]){
  if(p>2)P.push(p);
  if(p*p<=limit)for(let j=p*p;j<=limit;j+=p) C[j]=1;
}
function threshold(M){
  const limit=(1n<<BigInt(M))-1n, all=limit^1n;
  const seen=Array(M).fill(0n);
  const shift=Array.from({length:Math.log2(M)},(_,i)=>BigInt(2**i));
  const dst=shift.map(h=>{
    const run=(1n<<h)-1n;let m=0n;
    for(let j=h;j<BigInt(M);j+=2n*h)m|=run<<j;
    return m;
  });
  let x=0n, remaining=M;
  for(let i=0;i<P.length;i++){
    x=((x<<1n)|BigInt((P[i]>>1)&1))&limit;
    if(i<M-1)continue;
    const r=i&(M-1);
    if(seen[r]===all)continue;
    let y=x;
    for(let j=0;j<shift.length;j++)y^=(y<<shift[j])&dst[j];
    seen[r]|=y&all;
    if(seen[r]===all&&!--remaining)return [i+1,P[i]];
  }
  throw Error("coverage did not finish");
}
for(const [M,count,p] of [[64,966,7607],[128,2111,18439],
 [256,4352,41617],[512,10217,107243],[1024,19965,224309],
 [2048,47430,577937],[4096,135600,1807577],[8192,225260,3126323],
 [16384,499111,7354891]]){
  const actual=threshold(M);
  if(actual[0]!==count||actual[1]!==p)throw Error([M,actual]);
}
```

For a fair independent bit tape only, the M-long blocks of each fixed phase are disjoint, and each fixed transformed coordinate is fair by invertibility. After at least t blocks per phase the coverage failure probability is at most M(M−1)2^(−t), without assuming independence between phases. This makes M log M a model scale, not a prime estimate. A genuine phase-uniform bound on the first witnessing block for each (phase,mask), or a lower bound on the number of witnessed masks rather than full coverage, would turn this static certificate into a rate. Normal contiguous word statistics do not supply such a bound; see [Hadamard's slow balanced tapes](https://github.com/eliottcassidy2000/math/blob/4f2cdfa9299ce8d22d370ca4c7d646ec3e521556/research/gilbreath_normal_residue_tapes_arbitrarily_slow_dyadic_radius_20261214.md).

Related restriction argument: [terminal Lucas low-bit antichain on main](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md). [Hardy's multiscale prime panels](https://github.com/eliottcassidy2000/math/blob/fbc78f9445071f977262174154d8f7fdccb0c4fc/research/hardy_gilbreath_reverse_pascal_mass_multiscale_prime_panels_logstar_20261214.md) give an asymptotic rate by a different mechanism. The fixed floor here is intended to complement, not replace, that analytic step.

## Follow-up: full variation certifies a tail past the block width

[The permanent-tail panel extension](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md) observes that if a local coefficient at s takes **both** values across blocks in each phase, c_s itself cancels when comparing the blocks. Thus some c_(Mh+s)=1 with h≥1. This is independent for every s, *including s=0*. Appending the following fork of the same replay verifies all classes under this stronger requirement:

| M | Labels | Last prime |
|---:|---:|---:|
| 4,096 | 135,600 | 1,807,577 |
| 8,192 | 226,057 | 3,138,383 |
| 16,384 | 499,111 | 7,354,891 |

In particular the original largest prefix already proves **16,384** paid drivers at orders **at least 16,384**, contributing a permanent mass of **32,768** after all smaller orders are discarded. For a programmatic check, take `threshold` directly above, replace `all=limit^1n` by `all=limit`, add a second array `zeros=Array(M).fill(0n)`, and require both arrays to have reached `all` in both completion tests. After `seen[r]|=y`, also use `zeros[r]|=y^all`. The resulting thresholds are the displayed values. Credit for the comparison step goes to the panel extension; this replay increases its fixed cutoff and verifies that the largest original prefix required no additional labels. The cutoff is fixed, not proportional to the later depth.
