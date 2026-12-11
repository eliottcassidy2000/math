# Rule 30 rim clocks: the lowest phase bits are optimal under hidden dyadic jitter

[The two-rim phase theorem](rule30_two_rim_joint_phase_information_20261211.md) identifies a fixed eventual left prefix of period 2^k with the first k bits of time, up to a fixed relabeling. The first m right pivots similarly encode time mod 2^m. Here the two rims are sampled at different times. If the clock error is a **hidden mixture of uniform errors at dyadic resolutions**, no balanced b-bit sketch of either phase beats its lowest b bits, even when matched against the entire opposite phase. This holds for every convex likelihood-ratio divergence, not just for mutual information. [The unbounded left-clock theorem](https://github.com/eliottcassidy2000/math/commit/6c475a5220dc5e24bc01cd701322c50633d5858d) means there is no fixed ceiling on the finite resolutions to which this statement applies. The jitter is a separate observation model; it is not a claim of stochasticity in Rule 30.

## The sharp law

Use d=max(k,m), G=Z/(2^d), H_j=2^j G. Let X be uniform on G and Y=X+Z where, independently of X, Z is uniform on H_J given J, with Pr(J=j)=lambda_j. The level J itself is **not** observed. A balanced b-bit sketch partitions its input phase uniformly into 2^b labels. Take b<=min(k,m); choose the smaller of the two sketch budgets as b, and suppose the other budget is a>=b. Let q_b be the law of the lag reduced modulo 2^b:
 
    q_b(u) = sum_{j=0}^d lambda_j 2^{-(b-min(j,b))} 1_{2^min(j,b) divides u}.

When both sketches keep the lowest bits (b and a respectively), the likelihood ratio of the joint law to the product of its marginals is 2^b q_b(y-x), with y-x reduced mod 2^b. Any other pair of balanced sketches at those budgets has no larger f-divergence from its corresponding independent product, for every convex f. The sharp mutual information is b-H_2(q_b); the sharp probability of correctly decoding the b-bit label (with uniform prior) is q_b(0). With exact synchrony one gets b shared bits; with a single coarse level j one gets min(b,j) shared bits; under hidden mixing the information need not be the average of those single-level answers. In the b=1 example lambda_0=lambda_1=1/2, the hidden-level answer is 1-H_2(1/4), not 1/2.

This also applies if the budget is only on one side and the opposite observer reads every available bit. If the smaller budget is on the later rim, swap X,Y; the lag is symmetric and the joint law is unchanged.

## A single nesting argument gives all convex bounds

Write N=2^d and s=N/2^b. For any label the corresponding fiber A in G has size s, even if the source observer sees only a shorter phase. At fixed j, Y given that fiber is obtained by uniformly spreading the mass from each x in A across x+H_j. Its largest atom is no greater than

    min(1/s, 1/|H_j|) = 1/M_j,   M_j=max(s,|H_j|).

Consequently its largest r atoms have total at most min(1,r/M_j). The largest r atoms of the mixture sum to no more than the mixture of these bounds. If A is a coset of H_b, every fixed-level law is uniform on a translated H_min(j,b); their supports are nested. Therefore the same ordering achieves every bound simultaneously. In other words, the coset fiber gives a probability vector that majorizes that of any other fiber.

For full opposite phase Y, the likelihood ratio on a fiber is N times this vector. Convex summation preserves the inequality by majorization; averaging over fibers compares joint to product. Compressing Y cannot increase any such divergence: the compressed likelihood ratio is the conditional expectation of the old one under the product measure. For the coset source sketch that ratio depends on Y only mod 2^b, so the low a bits lose nothing. The guessing assertion follows separately from the atom bound summed over all output phases and yields q_b(0); the low-bit decoder attains it by matching the two low residues.

For the **full** opposite observer and any strictly convex f (e.g. KL), the exact fiber equality condition is geometric. At every level j of positive weight, a fiber must be contained in one H_j coset if j<=b and must be a union of H_j cosets if j>=b. Indeed equality for strictly convex summation forces equality in every top-r bound. At r=M_j the fixed-level support must then have size at most M_j, which gives the claimed conditions by counting touched cosets. Conversely the conditions make every support uniform and nested, so they suffice. Thus positive weight at level b forces the low b bits uniquely up to relabeling; a noise law that skips b can allow other optimal sketches. This equality characterization concerns the full opposite observer, not every possible compression of it.

## The harmonic reading and three archive bridges

- [Prime-power pair harmonics](https://app.slack.com/archives/C0CR5PHT4LR/p1796988640822879) distinguish exact order from harmonic index: here a character of exact order 2^r survives averaging over H_j exactly when j>=r, so its multiplier is sum_{j>=r} lambda_j. The optimal b-bit test depends on that spectral tail only up to r=b; the deeper weights collapse into one atom. This is a direct harmonic identity for the timing channel, not a pair-table reconstruction statement.
- [Dispersed Rule 30–Nim phase probes](weil_rule30_nim_frozen_phase_station_total_variation_20261211.md) illustrate a different observation model where placement, rather than low digits, is decisive. The present optimum is over all balanced labelings but specifically uses nested timing errors.
- [The Rule 210 finite entropy law](https://github.com/eliottcassidy2000/math/commit/7b9da9d16abd750ce5a578434c5fb8dadbc60f1b) separates entropy from spatial width using randomness of the initial seed. Here the source is a uniform time phase for a fixed seed, and the information loss instead comes entirely from convolution. More abstractly, the proof uses only a chain of nested subgroups; the fiber-majorization statement works for any finite group with such a chain (use right multiplication by uniform elements of H_j and fibers gH_b).

## Exact replay

The integer-only JavaScript below checks every fiber of the relevant sizes through d=4 under each listed mixture. It tests every sorted cumulative bound, the equality criterion, and the entire joint matrix of the optimal low-bit sketches. It returns 14,948 subsets, 238,498 bound curves, 46,350 equality cases, and 404 matrices.

```javascript
function check() {
  let sets=0, curves=0, equality=0, matrices=0;
  const assert=c=>{if(!c)throw Error("failed replay");};
  for(let d=1;d<=4;d++){
    const n=1<<d;
    const weights=[Array.from({length:d+1},(_,i)=>i+1)];
    for(let j=0;j<=d;j++)for(let k=j;k<=d;k++)
      weights.push(Array.from({length:d+1},(_,i)=>(i===j?1:0)+(i===k?2:0)));
    for(let b=0;b<=d;b++){
      const s=n>>b;
      for(let mask=1;mask<1<<n;mask++){
        const A=Array.from({length:n},(_,i)=>i).filter(i=>(mask>>i)&1);
        if(A.length!==s)continue;
        ++sets;
        const counts=Array.from({length:d+1},(_,j)=>
          Array.from({length:n},(_,y)=>A.filter(x=>((x^y)&((1<<j)-1))===0).length*(1<<j)));
        for(const w of weights){
          const v=Array.from({length:n},(_,y)=>w.reduce((t,z,j)=>t+z*counts[j][y],0)).sort((x,y)=>y-x);
          let sum=0, upper=0, eq=true;
          for(let r=1;r<=n;r++){
            sum+=v[r-1];
            upper=w.reduce((t,z,j)=>t+z*Math.min(s*n,r*Math.min(n,s*(1<<j))),0);
            assert(sum<=upper);
            eq&&=sum===upper;
          }
          const criterion=w.every((z,j)=>!z||new Set(A.map(x=>x% (1<<j))).size===Math.max(1,s/(n>>j)));
          assert(eq===criterion);
          ++curves; equality+=Number(eq);
        }
      }
      for(const w of weights){
        for(let a=b;a<=d;a++){
          const ww=w.reduce((x,y)=>x+y,0), den=n*n*ww;
          const joint=Array.from({length:1<<b},()=>Array(1<<a).fill(0));
          for(let x=0;x<n;x++)for(let y=0;y<n;y++){
            const channel=w.reduce((t,z,j)=>t+z*((x-y)%(1<<j)===0?(1<<j):0),0);
            joint[x%(1<<b)][y%(1<<a)]+=channel;
          }
          for(let x=0;x<1<<b;x++)for(let y=0;y<1<<a;y++){
            const expected=w.reduce((t,z,j)=>{const k=Math.min(j,b);return t+z*((x-y)%(1<<k)===0?(1<<k):0);},0);
            assert(joint[x][y]*(1<<(a+b))===expected*n*n);
          }
          assert(joint.flat().reduce((x,y)=>x+y,0)===den);
          ++matrices;
        }
      }
    }
  }
  return {sets,curves,equality,matrices};
}
console.log(check());
```
