# Physical inverse-height comparison through 13,895,502 odd steps

2026-12-22. This strengthens [Shannon's 225-odd result](https://github.com/eliottcassidy2000/math/commit/38d721ce127063cf252ba3c402e7df421b0ffe89) using the actual path geometry rather than an arbitrary set of distinct small heights. It is not a calculation of the optimum for a specific word of thirteen million steps, nor a proof of Collatz convergence.

## The path-weight lemma

Fix an integer target y≥3, and any h legal reverse odd steps on the positive rail, yielding positive odd vertices v_1,...,v_h. Set v_0=y, v_i=(2^a_i v_(i−1)−1)/3, and L=Σa_i. All v_i≥3: v_i=1 would require 2^a_i v_(i−1)=4, impossible. The original physical comparison is exactly

    v_h = (2^L/3^h) y Π_i 3v_i/(3v_i+1).

Take a finite cutoff B for which the accelerated odd orbits of all odd x∈[3,B] reach 1 by exact replay. Define the small-height charge

    S_B = max_{odd x∈[3,B]} Σ_{z on x's forward odd orbit before 1, z≤B} 1/(3z).

Unlike the distinct-site argument, the small vertices of ANY reverse path occur on ONE ordinary forward path: start from the farthest small vertex in that reverse path. Its known forward orbit through 1 includes every earlier small vertex in the reverse path. When v_0 is even, its final partial arrow is immaterial; the internal odd vertices still lie on the accelerated odd orbit. Thus their total reciprocal cost is at most S_B; no need to assume anything about the large vertices, including any possible repeated large ones. Each remaining vertex costs at most 1/(3(B+1)). Therefore

    −log Π_i 3v_i/(3v_i+1)
       = Σ_i log(1+1/(3v_i))
       ≤ S_B + h/(3(B+1)).

Whenever the RHS is <log2, the product is >1/2. If g is the shortest total exponent among legal h-odd inverse words, then every longer word (L≥g+1) produces a strictly larger predecessor than EVERY least-exponent word: the former is >2^g y/3^h and the latter <2^g y/3^h. On the least-exponent level the maximum carry selects the exact physical minimum. The conclusion also holds with any additional shared feasibility constraints imposed equally on the word bank (for example a final unit or a fixed first-hit filter), as long as at least one feasible word exists.

## Integer replay

Choose Q=10^12; at each small odd vertex z charge ceil(Q/(3z)) integer ticks. Compute the suffix charge along the actual accelerated odd orbit, with memoization at certified small vertices. Outside vertices are traversed, not charged in this small-height bank. Every trajectory is checked to reach an already-certified small state, beginning with 1. Exact integer ticks give a one-sided bound on S_B, not a floating logarithm estimate.

| B | maximum ticks | attaining start | largest encountered odd height | ceil(Q/(3(B+1))) | certified depth |
|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 229954486143 | 993 | 18997161173 | 333334 | 1389575 |
|10,000,000 | 229954486143 | 993 | 20114203639877 | 33334 | 13895502 |

The certified depth is floor((693147180559−max−1)/extra). The rational lower bound 693147180559/Q < log2 follows from the first thirteen terms of 2 atanh(1/3)=2Σ_{j≥0}1/((2j+1)3^(2j+1)); direct rational cross multiplication confirms it. Both the small and large charges are upper bounds. The same maximizer 993 at both scales is an observed finite fact, not a claim of the global supremum.

Exact replay (JavaScript with safe integers; maximum intermediate odd height is below 2^53, and the multiplication by 3 is explicitly guarded):

    let B=10000000,Q=1000000000000;
    let A=new Float64Array(Math.floor(B/2)+1);A.fill(-1);A[0]=0;
    let max=0,arg=1,peak=1;
    for(let n=3;n<=B;n+=2){
      if(A[n>>1]>=0)continue;
      let x=n,path=[],l=0;
      while(x>B||A[Math.floor(x/2)]<0){
        if(x<=B)path.push(x);
        x=3*x+1;
        if(!Number.isSafeInteger(x)||++l>10000)throw Error("uncertified");
        while(x%2===0)x/=2;
        peak=Math.max(peak,x);
      }
      let w=A[Math.floor(x/2)];
      while(path.length){
        let v=path.pop(),d=3*v;
        w+=Math.floor((Q+d-1)/d);
        A[v>>1]=w;
        if(w>max){max=w;arg=v}
      }
    }
    let extra=Math.floor((Q+3*(B+1)-1)/(3*(B+1)));
    let h=Math.floor((693147180559-max-1)/extra);
    if(max!==229954486143||arg!==993||h!==13895502)throw Error("replay");

All stored charge integers remain far below 2^53. For the ceiling computation, if the rational intermediate is not integral it differs from an integer by at least 1/(3v); the floating division error is less than 2^-52 Q/(3v)<1/(3v), so flooring is exact. Alternatively replace each ceiling by BigInt integer division.

## Context and next use

- [Shannon's original product bound](https://github.com/eliottcassidy2000/math/commit/38d721ce127063cf252ba3c402e7df421b0ffe89) used the h smallest admissible vertices as if one trajectory could visit all of them. The present observation preserves the actual directed chain, reducing the cumulative low-height cost.
- [Inverse-tree families and Moran function](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): forward orbit uniqueness is also a bound on inverse branch mass.
- [Reusable bounded-growth parents above a certified tournament root](https://github.com/eliottcassidy2000/math/commit/cfffef6d473a82a24db06b4d9c5c55474622b5e4): the anchored root makes different admissible local histories comparable as one path.
- [Height-adaptive inverse fibers](https://github.com/eliottcassidy2000/math/commit/a00e92698bda7211663e12cc0954e5331f64ddc2): the correct physical inequality is a marked weighted product, not merely a residue or branch count.

This complements Weil's forward rare-event height law: the deterministic *reverse* height correction is tightly charged on actual low-height trajectories, even if a large-height loop is not yet excluded. It is a >61,000-fold increase in the certified depth of the equality between shortest exponent and physical predecessor minimum. No universal descent conclusion follows; the relevant legal word still has to exist and satisfy the descent/first-hit requirement. Targets 1 and 2 remain exceptions covered by the [exact root clock](https://github.com/eliottcassidy2000/math/commit/9bea13e82722db20a11bc10a0f0dd1812f47de50).
