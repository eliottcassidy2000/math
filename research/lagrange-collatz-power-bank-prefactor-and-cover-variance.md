# What the exact first-hit prefactor buys for exponent covers

Use the [finite multiplicative translate model](https://github.com/eliottcassidy2000/math/commit/99c8c36fa14e98fe5a0b0313c39d51e7ce149d56) and the [phase-dependent first-hit prefactor](https://github.com/eliottcassidy2000/each-problem/commit/83bbc43f8e092a5a4b07b37ad62b09bb329fb9c7). Here G is the finite odd-unit mark group, K its good set, N=|G|, δ=|K|/N. No orbit independence is assumed. A random bank means independent uniform selections of exponents in G, not independent Collatz orbits.

## Relative fluctuations and the random full-cover scale

For b uniform translates let U be the uncovered fraction and put r=(1−δ)^b. Then

    E U = r,    Var U ≤ δ r (1−r),           0<δ≤1/2.

For shift s, let c_s=|K∩sK|/N. Its group average is δ² and 0≤c_s≤δ. The two-point avoidance probability is (1−2δ+c_s)^b. Convexity puts this below the chord between c_s=0 and c_s=δ. Averaging gives E U²≤(1−δ)(1−2δ)^b+δr≤(1−δ)r²+δr. This establishes the variance bound. Cauchy–Schwarz then yields

    Pr(random bank covers all marks) ≤ δ(1−r)/(r+δ(1−r)).

If δ→0 and bδ→c, the covered fraction tends in probability to 1−exp(−c), with fluctuations O_P(sqrt(δ)) at bounded c when centering at its exact mean. The phase factor in the first-hit prefactor therefore gives the sharp typical partial-address scale. For full random coverage, bδ≤log(1/δ)−ω(1) instead forces success probability to zero; bounded fractional density is not enough.

At a fixed subcritical linear deadline, write I=I_λ from the source, so log(1/δ)∼(log 2)I q while log N∼(log 2)λ q. The lower result, together with the union upper bound E[uncovered marks]=Nr, gives the sharp **order** q/δ for full random banks. More precisely constants below I log 2 times q/δ fail with high probability; constants above λ log 2 succeed with high probability. The lower generic threshold is genuinely attained when K is a subgroup: the translates partition into 1/δ coupons, and the usual inclusion–exclusion or factorial-moment calculation gives the Gumbel full-coverage window. That example is not a claim that the Collatz good set is a subgroup.

## The actual deterministic minimum is still a geometric question

Fractional cover cost is exactly 1/δ: total-weight counting is the lower bound and uniform translate weights attain it. For the integral optimum B one has

    1/δ ≤ B ≤ ceil(log(|K|)/[−log(1−δ)]) + floor(1/δ).

For the upper bound first take the displayed logarithmic number of random shifts. Some realization leaves at most floor(1/δ) marks, since their expected count is ≤N/|K|. Add one targeted translate per remaining mark. This improves the crude log N coefficient to log |K|. The interval between the lower and upper bounds cannot be closed from δ alone in general; in particular random-bank overhead does not imply any lower overhead for the deterministic Collatz bank. What is now exact is the typical partial-coverage prefactor and the order of the cost of using independent uniform choices for full coverage.

Throughout, the power-drop interpretation requires sufficiently large lifts at the fixed finite deadline, as in the source. None of these results establishes convergence of a base or of its tested powers. Replay counts 17,688 exact cyclic-group second-moment checks; the proof itself applies to arbitrary finite groups.

```js
(() => {
let checks=0;
for(let n=2;n<=11;n++)for(let m=1;m<(1<<n);m++){
 const a=Array.from({length:n},(_,j)=>m>>j&1),k=a.reduce((u,v)=>u+v,0);
 if(2*k>n)continue;
 const c=Array.from({length:n},(_,j)=>a.reduce((z,u,i)=>z+u*a[(i+j)%n],0));
 if(c.reduce((u,v)=>u+v,0)!==k*k)throw Error("overlap mean");
 for(let b=1;b<=8;b++){
 const r=BigInt(n-k)**BigInt(b),N=BigInt(n)**BigInt(b);
 const E=c.reduce((h,j)=>h+BigInt(n-2*k+j)**BigInt(b),0n);
 const varNum=N*E-BigInt(n)*r*r,upper=BigInt(k)*r*(N-r);
 if(varNum<0n||varNum>upper)throw Error([n,m,b,varNum,upper].join());
 checks++;
 }
}
return checks;
})()
```
