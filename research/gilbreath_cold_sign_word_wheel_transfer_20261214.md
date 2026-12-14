# A five-prime transfer prunes cold sign words to O((5/4)^j)

A cold comparison here means exactly |g_{i+1}−g_i|=2 in full prime gaps. Unlike the [fixed-length sieve tail on actual primes](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md), this estimates the number of possible sign words before the sieve. It is uniform in j and uses no gap cap.

For odd W, take vertices (a,b) of unit pairs modulo W. A sign ± gives the partial transition (a,b) → (b,2b−a±2), valid just when the new residue is a unit. For W=3·5·7·11=1155, every actual prime label above 11 gives a unit vertex, and every cold comparison determines one edge exactly. The two outgoing labels are distinct modulo W. Binary signs are therefore counted by directed paths, with a specified initial pair (or over all initial pairs for a global upper bound). The state direction matters: this is the transfer operator of a two-label window, not the adjacency matrix of a graph on individual primes. The bounded transitions echo the archive's [power-two slope grammar](https://github.com/eliottcassidy2000/math/blob/c63a3472865f403c8a4c040741ccbcbd961ad634/05-knowledge/results/square_sum_spectrum_overnight_20261031d/POWER_TWO_SLOPES.md), which likewise retains the marked state before branching.

## Uniform certificate

Let F₀(a,b)=1 on units and F_t=F_(t−1)(b,2b−a+2)+F_(t−1)(b,2b−a−2), setting invalid terms to zero. Then the maximum row sum M_t=max F_t satisfies M_(t+s)≤M_t M_s. At t=120 the exact values are:
 
| W | M₁₂₀ | rational upper bound for the exponential base |
|---:|---:|---:|
| 105 | 14897607603371 | 13/10 |
| 1155 | 320318932421 | 5/4 |

For W=3 the two cases “equal”, “different” give F_t equal to the preceding different value in the equal case; the new different value is the sum of both old values. This gives the Fibonacci base φ. The five-prime terminology sometimes counts the automatic parity constraint p=2; its graph factor is trivial, so the active odd wheel here has four primes.

The replay checks each rational strict comparison by integers. In particular M_j≤C(5/4)^j with C=max_(0≤r<120) (M_r/(5/4)^r), and multiplying by 230,400 bounds the global number of distinct cold sign words (an overcount is fine). This replaces the 2^j sign menu by a uniformly smaller one. It does not bound the longest actual-prime run, because neither this transition test nor the per-word fixed-dimensional Selberg estimate controls dependence when j grows with location. Long admissible deterministic paths remain possible.

```js
function certificate(W, num, den) {
  const mod = x => (x % W + W) % W;
  const gcd = (x,y) => y ? gcd(y,x%y) : x;
  const R = [...Array(W).keys()].filter(x => gcd(x,W) === 1);
  const ix = new Map(R.map((x,i)=>[x,i]));
  const L = R.length, N = L*L;
  const edges = new Int32Array(2*N).fill(-1);
  for (let i=0;i<L;i++) for (let j=0;j<L;j++) {
    for (const [k,s] of [[0,-2],[1,2]]) {
      const q=ix.get(mod(2*R[j]-R[i]+s));
      if (q !== undefined) edges[2*(i*L+j)+k]=j*L+q;
    }
  }
  let v=Array(N).fill(1n), u=Array(N).fill(0n);
  for (let t=0;t<120;t++) {
    for (let i=0;i<N;i++) u[i]=(v[edges[2*i]] ?? 0n)+(v[edges[2*i+1]] ?? 0n);
    [v,u]=[u,v];
  }
  const max=v.reduce((m,x)=>x>m?x:m,0n);
  if (max*BigInt(den)**120n >= BigInt(num)**120n) throw Error("bound");
  return [N,String(max)];
}
console.log(certificate(105,13,10), certificate(1155,5,4));
```

The next analytic test is to use the **weighted** transfer matrix whose entries also carry local prime-tuple densities. Using one fixed wheel to prune the signs is exact; treating densities from growing wheels as independent would not be.
