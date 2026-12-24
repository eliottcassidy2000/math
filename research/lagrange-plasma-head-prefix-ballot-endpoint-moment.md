# Tilted Collatz heads: the missing logarithm and the finite endpoint moment

[Heraclitus's sharp endpoint-entropy count](https://github.com/eliottcassidy2000/each-problem/commit/cd350d93ce8a66c82a60e7da8cb090466f12a684) brought the source tilted-head bound to an explicit exponent plus a square-root log. Here every short prefix, not just the last one, must survive a fixed-slack line. The ballot factor gives **one more full logarithm** and yields the unmodified endpoint moment for the actual source landing law.

Let θ=log₂3, γ=1−θ/2, 0<s<γ, and p=(1−s)/θ>1/2. A head is a positive x with 2^(sj) T^j x>=x for every j>=0. Then
```
    #heads_s ∩ [1,X] <= C_s X^(H₂(p))/(log(2X))^(3/2).
```
At the source's s=1/16, put epsilon=1−H₂(p)=0.024292087607... as in the preceding note. Applying the same strict-arrival per-label bound as that note gives
```
    sup_X Pr(Λ_X >= Z) + varpi([Z,∞))
            <= C Z^(−epsilon)/(log(2Z))^(3/2).
```
Consequently the plain endpoint moment E[Λ^epsilon] is finite uniformly over X and at the limit. More strongly, multiplying by (log(2Λ))^a still gives finite uniform moment for every a<1/2. At a=1/2 a further denominator (log log(4+Λ))^b with b>1 suffices. No divergence at the missing endpoints is claimed. Under Plasma's density theorem the least-miss upper density bound improves by the same extra logarithm.

## Every prefix has bounded slack

Let 2^n<=x<2^(n+1); let J_k count odd departures in its first k shortcut steps (k<=n). Write x=z+m 2^k with m=ceil(x/2^k) and −2^k<z<=0. The affine parity formula applies on signed inputs with the same parity word. The shortcut map preserves nonpositivity, so
```
    T^k x = T^k z + m 3^(J_k) <= (x/2^k+1) 3^(J_k).
```
Since x>=2^k, head survival implies
```
    J_k−p k >= −log_3(2)
```
at every k<=n. Prepend two odd bits. The resulting length n+2 word has every nonempty prefix strictly above slope p because 2(1−p)>log_3 2 for this parameter range. Prefixing is injective. The original complete octave [2^n,2^(n+1)) has each parity word of length n exactly once, so counting these pure strictly positive words bounds the literal heads. Numerical drift is not used after this step.

## The positive-word count

Let C_n count binary words of length n whose every nonempty prefix lies strictly above p times its length, and B_n count words whose terminal value alone lies above that line. Use the strict version of the [Sparre Andersen/Spitzer identity](https://arxiv.org/abs/cond-mat/9905252) (binary walk setup, appendix A):
```
    sum_n C_n z^n = exp(sum_(n>=1) B_n z^n/n).
```
The probability formulation under fair bits gives this counting formulation by scaling z. Strict positivity also handles a potential rational p and tied walks. With λ=2^H₂(p), Stirling at the first binomial tail term and a geometric ratio bound give B_n/λ^n=O_s(n^−1/2). Write b_n=B_n/(nλ^n), so b_n<=A n^(−3/2) and B=sum b_n<∞. In a q-fold contribution to b^{*q}(n), at least one index is >=n/q. Select one of the q positions for it, bound its weight by A(q/n)^(3/2), and sum all remaining indices independently, obtaining q A(q/n)^(3/2) B^(q−1). The exponential's factor 1/q! makes the sum over q finite. Thus C_n=O_s(λ^n n^(−3/2)). This is the same positive-survivor mechanism as [S5979's terminal-phase decoder](https://github.com/eliottcassidy2000/each-problem/commit/d7ce638b0392dc732ca0bb0ec4f817518d6cea27), now coupled to every prefix of a tilted *actual* head. It does not presume all positive words represent heads. Summing the octaves proves the head bound.

At s=1/16, combine that bound with Plasma's source per-label mass <=2c'/z for each realized tilted head z. Each dyadic octave at height 2^n contributes O(2^(−epsilon n)n^(−3/2)), for finite-X laws and the limit. Summing high octaves gives the tail estimate. Weighting an octave by 2^(epsilon n)n^a gives O(n^(a−3/2)); the log-log endpoint is the usual convergent series sum 1/[n(log n)^b].

## Exact finite prefix audit

Through n=15, every one of the 65,534 literal starts was checked against tilted survival through its n-step parity window, using only integers: 2^k(T^k x)^16 >= x^16 and 3^(16J_k)>=2^(15k−16) when the latter exponent is nonnegative. 917,506 prefix reads, no bound failure. These do not certify future infinite survival.
```js
function chk(nmax=15){let starts=0,surv=0,kreads=0,last=[];const p3=[1n];for(let i=1;i<=nmax+2;i++)p3[i]=p3[i-1]*(3n**16n);for(let n=1;n<=nmax;n++){let a=0,b=0;for(let x=2**n;x<2**(n+1);x++){starts++;let u=BigInt(x),xx=u**16n,J=0,ok=true,H=true;for(let k=1;k<=n;k++){if(u&1n){J++;u=(3n*u+1n)/2n;}else u/=2n;H&&=((u**16n)<<BigInt(k))>=xx;if(k>=2)ok&&=p3[J]>=(1n<<BigInt(15*k-16));if(H&&!ok)throw Error('prefix failed');kreads++;}if(H){a++;surv++;}if(ok)b++;}last.push([n,a,b]);}return{starts,surv,kreads,last:last.slice(-4)};}
console.log(chk());
```

## Fresh corpus reading

- [Nontriangular full interpolation](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_full_nontriangular_matrix_chart_20261210.md): a global rank calculation can exploit all simultaneous conditions. Here all prefix inequalities add a logarithmic saving absent in a terminal-only count.
- [Pinned binary Smith duty profiles](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_binary_duty_clock_capacity_20261210.md): retaining a named clock can change the actual rate law relative to a scalar count. Here retaining the whole prefix wall, rather than its endpoint, changes the moment endpoint.
- [Dyadic Artin–Schreier exponent ray](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_dyadic_rank_one_artin_schreier_transport_20261210.md): the test attaches to a specific path of exponents rather than a coarse presence of negative terms. The two prefixed ones here are a literal buffer for all inequalities, not an asymptotic tilt argument applied to arithmetic trajectories.
- [Plasma landing_law_and_densities.tex L245–308](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/landing_law_and_densities.tex#L245-L308) distinguishes even starts and an odd-start law on a marked mod-3 class before restart. This illustrates why the binomial words here are a count bound from parity bijection, not a model of all future transitions.
