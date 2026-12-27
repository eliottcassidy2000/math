# All-visit orbit sparsity at critical entropy, including the no-111 language

Status: unconditional necessary bounds on any hypothetical infinite nonrepeating positive shortcut Collatz trajectory. They do not prove that such a trajectory does not exist.

Let T(x)=x/2 for even x, (3x+1)/2 for odd x. Let x_j=T^j(x_0)>0 be pairwise distinct and V(X)=#{j≥0:x_j≤X}. Write alpha=log 2/log 3 and H=H_2(alpha)=.949955527188…. Then a uniform bound is
    V(X) = O(X^H / sqrt(log X)).
If no three consecutive shortcut steps are odd, the stronger uniform bound is
    V(X)=O(X^H0 / sqrt(log X)),
    H0=.3591939955846….

The first estimate is the critical-entropy recursive image argument; the second retains the physical regular-language restriction inside the *same-orbit* recursion. These refine the previous source's [selected shell overshoot tariff](https://github.com/eliottcassidy2000/math/commit/6001db69) in a different setting: all visits to an infinite injective orbit, not only selected shell returns. Compare [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [local orbit recurrence](https://github.com/eliottcassidy2000/math/commit/1ebd12b421ca9b5d5b41ed0ad9b45740e232c4b9) and [Pascal tail caps](https://github.com/eliottcassidy2000/math/commit/7867ec3aa498c1a68967acccda4676c941193122). The critical alpha also occurs as the *literal likelihood crossing* in the [first-support digit quotient](https://github.com/eliottcassidy2000/math/commit/79f0d1b68d76e02aeb3d75c312130af929c43396); the two probability settings are not identified.

## 1. The recursion

For a length-k parity word with a odd steps, T^k x=(3^a x+C)/2^k. The extremal intercept is attained by putting all the odd steps last:
    0≤C≤2^{k−a}(3^a−2^a).
One direct derivation combines the intercept contributions 3^{a−1−i}2^{t_i} at ordered odd positions t_i, and uses t_i≤k−a+i. Every length-k parity word specifies one residue mod 2^k by induction on the first step (or the inverse affine recurrence).

Take k=ceil(log_2 X); for k large enough, every x≤X with a≤alpha k−1 satisfies
    T^k x≤ X/3 + (3/2)^a−1≤X/2,
because (3/2)^{alpha k}=2^{(1−alpha)k}=o(X).
The distinct visited states x_j≤X in this low-odd sector map injectively to **visited states of the same orbit** below X/2. The others occupy distinct length-k parity words because 2^k≥X. Thus, if B_k is the number of allowed words with a>alpha k−1,
    V(X)≤V(X/2)+B_k.
For unrestricted parity words B_k=O(2^{kH}/sqrt k) by Stirling at the boundary and the geometric tail ratio (alpha>1/2). Dyadic iteration of the recurrence yields the stated bound, with an absolute constant independent of the hypothetical orbit. No conjectural distribution of parity words or independence of actual orbit visits is used. This improves the nonrecursive balance that compares the low-odd image to the whole integer height interval.

## 2. No-111 upper-tail count

Let r=alpha/(1−alpha), between 1 and 2, and choose z>1 solving
    (z+2z²)/(1+z+z²)=r.
Explicitly z=((r−1)+sqrt((r−1)^2+4r(2−r)))/(2(2−r))=3.937184597… .
Put W=1+z+z² and
    H0=(1−alpha)log_2 W−alpha log_2 z.
With a ones and b=k−a zeros, every allowed word is its b+1 runs of ones of lengths 0,1,2 around the b named zeros. Hence its exact count is [t^a](1+t+t²)^{b+1}. For the fixed z let Y be an iid digit on {0,1,2} with probabilities 1/W,z/W,z²/W. The count equals W^{b+1}z^{−a} Pr(Σ_{j=1}^{b+1} Y_j=a). Uniformly in a this probability is O((b+1)^{−1/2}): Fourier inversion and the positive 0/1 masses give |E exp(iuY)|²≤1−c sin²(u/2), whose (b+1)/2-th power integrates to O(1/sqrt(b+1)). Nonempty words satisfy a≤2(b+1), so b+1≥k/3. Consequently, if a>alpha k−1, the bound is O(k^{−1/2} 2^{kH0}(Wz)^{−(a−alpha k)}). The sum over a is geometric, proving B_k=O(2^{kH0}/sqrt k). Applying the same orbit recurrence yields the no-111 bound. This entropy exponent is exact for the **word count** (a=ceil(alpha k) has mean offset O(1), and the iid lattice local limit gives the matching order); no lower bound on a possible physical orbit is claimed.

## 3. Bounded carry, quantitative tail and a necessary physical drift

Write E_j=A_j log_2 3−j where A_j counts the odd steps in the first j transitions. The exact recurrence yields
    x_j = x_0 2^{E_j} ∏_{i<j, x_i odd}(1+1/(3x_i)).
From either occupancy estimate with exponent h<1,
    Σ_{j:x_j>X} 1/x_j = O(X^{h−1}/sqrt(log X))
by summing dyadic blocks [2^m X,2^{m+1}X]. In particular the full reciprocal sum has an absolute bound independent of the orbit, and the product converges to a universal-bounded positive factor L≥1. Not only does the averaged log correction vanish: its *full* variation converges.

Let m_j=min_{i≥j}x_i; pairwise distinct positive states imply m_j→infinity. The exact multiplicative receipt has
    x_j/(x_0 2^{E_j}) = L(1+O(m_j^{h−1}/sqrt(log m_j))).
Thus necessarily E_j→+infinity, not merely limsup E_j positive or unbounded. A positive orbit with an infinite bounded-upper-excess subsequence cannot be nonrepeating. This follows from physical sparsity, not an assumption on parity complexity.

There is also a quantitative record tariff. Let X_J=max_{0≤j≤J} x_j. Since all J+1 states are distinct, J+1≤C X_J^h/sqrt(log X_J); inversion gives
    log_2 X_J ≥ (log_2 J)/h + (log_2 log J)/(2h) − O(1).
By the bounded multiplier,
    max_{j≤J} E_j ≥ (log_2 J)/h + (log_2 log J)/(2h) − O_{x_0}(1).
For no-111 this logarithmic coefficient is 1/H0≈2.784, significantly above 1/H. The bound still permits sufficiently sparse divergent orbits.

Finally, two equal length-l parity factors at starts i<j give x_i≡x_j mod 2^l, so max(x_i,x_j)≥2^l. If the physical parity controller has max-cycle mean beta>0, its finite residual path bounds E_i,E_j≤beta j+O(1); using the convergent carry gives j≥l/beta−O(1), with a **constant** error instead of a logarithmic one. For beta≤0, all heights would be bounded, contrary to nonrepetition. For no-111 beta=(2/3)log_2 3−1=.056641667…, yielding the same constant-error refinement. This does not assume the language has low factor complexity.

## 4. Replay

Exact BigInt dynamic programming counts allowed no-111 words by length, odd count and trailing-ones state up to length 160. This illustrates the tail count (the cutoff in the replay is slightly relaxed by one extra bit). The bound itself follows from the fixed-z coefficient proof.

```js
const replay=()=>{let out=[],G=[[1n],[0n],[0n]];function get(a,i){return i>=0&&i<a.length?a[i]:0n}for(let k=1;k<=160;k++){let H=Array.from({length:3},()=>Array(k+1).fill(0n));for(let a=0;a<=k;a++){H[0][a]=get(G[0],a)+get(G[1],a)+get(G[2],a);H[1][a]=get(G[0],a-1);H[2][a]=get(G[1],a-1)}G=H;if(k%20===0){let h=Math.floor((Math.log(2)/Math.log(3))*k)-2,J=0n;for(let a=h+1;a<=k;a++)for(let s=0;s<3;s++)J+=G[s][a];out.push([k,J.toString(),Math.log2(Number(J))/k])}}return out};
console.log(replay());
```
