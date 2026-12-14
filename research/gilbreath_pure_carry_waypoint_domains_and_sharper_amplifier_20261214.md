# Pure carry seeds by waypoint domains

**Scope:** a flat-reference frozen Pascal cone with one source of weight two. No claim about simultaneous consecutive-prime windows, the prime-2 wall, or a bound on its integer values.

[Cauchy's extension lemma](https://github.com/eliottcassidy2000/math/blob/a4f121545172d428d7aaa74fd6f4de95a3a432a3/research/gilbreath_pure_carry_seed_amplification_and_exact_depths_20261214.md) takes an odd-first zero-flat seed with r marks at depth N to such a seed with r+1 marks at depth 2N+2. [Kaczynski's replay](https://github.com/eliottcassidy2000/math/blob/36e0580c51c699026a2b50f3c2b873efce48ee90/research/gilbreath_pure_gate_minimal_depths_and_odd_prefix_extension_20261214.md) found unrestricted exact depths 128 and 256 at orders six and seven, and an odd-first seed at 258. The following extends both tracks.

| Number of marks r | Exact ordinary zero-flat depth (where newly checked) | Exact odd-first zero-flat depth |
|---:|---:|---:|
| 6 | previously 128 | 130 |
| 7 | previously 256 | previously 258 |
| 8 | **512** | **514** |
| 9 | **1024** | **1026** |
| 10 | **2048** | **2050** |
| 11 | not checked here | **4098** |
| 12 | not checked here | **8194** |

Starting with the order-twelve odd seed and iterating the extension gives a zero-flat pure interaction for all r≥12 at depth

    8196·2^(r−12) − 2  =  (2049/2048)·2^(r+1) − 2.

The factor 2049/2048 is relative to the elementary depth lower bound. It is an upper bound, not an asymptotic equality or a proof that the +2 at the seed persists without growing under amplification.

## Why these depths are exact

Write B=2^(r+1). The whole span needs at least r+1 carries. For a fixed span n, the capacity of a two-rail split is max(0,floor(log₂ n)−v₂(n+1)), as in [Heraclitus's endpoint barrier](https://github.com/eliottcassidy2000/math/blob/ffff4a22ca463fd1eba03362aecffade5b8b4193/research/heraclitus_gilbreath_zero_flat_carry_seed_odd_end_power_barrier_20261214.md). For the binary case, subtract a rail from n. The chain cannot start within the trailing ones of n or go past its highest bit. Choosing the rail 2^floor(log₂ n)−1 attains the full available chain. This excludes every n<B and also n=B+1. At n=B an odd first segment would leave an odd span below B; its capacity is at most r−1, but the remaining r-segment run needs r carries. Thus the first possible odd-seed depth is B+2. A useful further pin at B+2: an odd first or last segment must have length one. A larger odd end would again leave an odd span strictly below B. These arguments exclude smaller depths without exhaustive search.

## Search as a two-rail waypoint problem

Instead of growing a composition only left to right, fix its endpoints and its first unit step (odd variant), or its first even step (ordinary variant). Give each remaining waypoint a domain of lattice points. For rank difference j−i, require coordinatewise increment, total increment at least j−i, and a carry count of zero when j−i=1, or at least j−i otherwise. Intersect each domain with the tests against *both* ends and the fixed first waypoint before enumerating choices. Fix the smallest current domain and prune all other domains using the same pair relation. This is exact for the specified endpoints and first step: each rejected value fails a required consecutive-run test. A cap during discovery is not an exclusion.

This uses the [two-axis carry register](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) as an ordered address rather than collapsing to the total depth. It is adjacent to [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) and to [all-order valuation-path certificates](https://github.com/eliottcassidy2000/math/blob/51a459b2d0b8e84044f789ba3e3175e8ba0197e8/research/ramanujan_gilbreath_all_order_valuation_path_certificate_oracle.md), but solves for places to put gates rather than evaluating a certificate on a supplied board.

## Independent replay with exact binomial coefficients

For a subset of chosen gates, its multilinear coefficient is the product of the exact binomial path counts between successive chosen vertices, times two for the named source and −2 for every mark in that subset. Verifying every coefficient directly does not depend on trusting either the waypoint search or the carry test used in discovery. All proper coefficients, including the flat term, are zero and the full coefficient is exactly half the modulus.

~~~js

function bin(n,k){let z=1n;k=Math.min(k,n-k);for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function verify(w){
 const r=w.length-1, n=w.flat().reduce((a,b)=>a+b);
 if(![2**(r+1),2**(r+1)+2].includes(n) || (n===2**(r+1)+2 && w[0][0]+w[0][1]!==1))throw Error("depth");
 const A=[[0,0]];for(const [x,y] of w)A.push([A.at(-1)[0]+x,A.at(-1)[1]+y]);
 const mod=1n<<BigInt(r+2);
 const b=A.map(([x,y],i)=>A.map(([X,Y],j)=>j>i?bin(X-x+Y-y,X-x)%mod:0n));
 for(let mask=0;mask<1<<r;mask++){
   let z=2n,p=0;for(let i=1;i<=r+1;i++)if(i===r+1||mask&(1<<(i-1))){
     z=z*b[p][i]*(i===r+1?1n:-2n)%mod;p=i;
   }
   if(mask===(1<<r)-1?z!==mod/2n&&z!==-mod/2n:z!==0n)throw Error("coefficient "+r+" "+mask);
 }
 return [r,n];
}

const seeds=[
  [[0,1],[2,37],[0,9],[9,0],[8,48],[11,4],[1,0]],
  [[0,1],[2,101],[0,9],[9,0],[1,6],[1,0],[17,110],[1,0]],
  [[0,4],[4,8],[8,16],[8,96],[42,0],[0,91],[1,4],[14,32],[176,8]],
  [[0,1],[2,221],[8,1],[1,8],[1,14],[1,8],[24,0],[1,222],[1,0]],
  [[0,4],[4,8],[8,16],[8,96],[26,128],[4,2],[4,248],[8,5],[15,0],[432,8]],
  [[0,1],[4,219],[0,33],[11,224],[4,2],[3,12],[7,16],[10,224],[3,252],[1,0]],
  [[0,4],[4,8],[8,16],[8,96],[26,128],[4,2],[12,240],[0,5],[1,2],[24,518],[934,8]],
  [[0,1],[4,507],[0,1],[9,482],[0,21],[3,4],[12,2],[10,481],[1,0],[3,508],[1,0]],
  [[0,1],[4,1019],[0,1],[9,994],[6,0],[0,15],[21,10],[4,2],[10,977],[1,0],[19,1004],[1,0]],
  [[0,1],[4,2043],[0,1],[22,961],[4,1017],[1,4],[5,34],[13,16],[8,4],[21,1986],[1,0],[7,2040],[1,0]]
];
for (const w of seeds) console.log(verify(w));
~~~

The next separate mathematical question is an explicit construction at B+2 for unbounded order, or an amplifier preserving a bounded additive excess. A construction at B itself cannot feed the odd-first amplifier, even if the cone is reversed.
