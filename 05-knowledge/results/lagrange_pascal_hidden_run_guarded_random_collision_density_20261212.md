# Random guarded Pascal tapes: one hidden run has a binomial collision law

2026-12-12. [Cauchy's minimum repair](cauchy_gilbreath_pascal_single_run_minimal_collision_counts_20261212.md) and [Euler's hidden-run formula](euler_passcal_guarded_last_step_collision_support_exact_odd_widths_20261212.md) identify the sparse and worst cases. Here sample the common background uniformly from all legal choices (no adjacent occupied positions) and ask how often it completes the hidden pair. This is a random model for the finite guarded binary-interior problem, not for prime gaps.

Use a single hidden run of length L=2^d≥4, with K=2^(u−1)−1 preceding blocks of each high parity and n=1+L(2K+1). The alternating bits on the hidden run are fixed up to exchange, the immediately preceding position is zero, and the common background is a uniform independent set of the preceding path of length 2KL. Let p_(L,K) be the probability that both tapes have equal Pascal weight on the hidden run. **Then**
`|p_(L,K)−binom(L,L/2)/2^L| ≤ binom(L,L/2)·2^(−L/2)·(3/5)^K.`
In particular the relative error is at most 2^(L/2)(3/5)^K. For K≥(log 2/(2 log(5/3))+ε)L with fixed ε>0, the completion probability is asymptotic to √(2/(πL)) as L grows.

## Conditional cancellation, three sites at a time

The read restricted to the hidden run is e_1 plus the XOR of the selected Pascal columns. For each pair of preceding blocks (length 2L), the columns on that run repeat: the even block contains the full column and all principal upsets U_s on nonzero low addresses s; the odd block contains the endpoint singleton E and zero columns. The nonzero U_s together with E span F2^L by the triangular Boolean inclusion matrix. Therefore for any nonzero Walsh character w on the hidden run, there is an input site type in each length-2L period with w·column=1.

In each period put a three-site interval around a site of that type, truncated only at the physical ends of the path. The centers are spaced 2L apart, so condition on the complement of the intervals. Their internal choices are conditionally independent. In each interval the empty set and the center singleton are both always legal, since both neighbors of the center belong to the interval whenever they exist. Their contributions to the character have opposite signs. There are at most five legal choices inside three sites, even before enforcing the conditioned neighbors. The magnitude of the conditional expectation in each interval is at most 1−2/5=3/5. Multiplying gives |E[(-1)^(w·read)]|≤(3/5)^K for every nonzero w. The deterministic e_1 shift changes only the signs of some expectations.

This works for a fixed hard-core fugacity λ>0 too (weight λ^k for a background with k occupied sites): replace 3/5 by `1−2 min(1,λ)/(1+3λ+λ²)` using the two guaranteed configurations and the total unrestricted three-site weight. The stated default is λ=1.

## From Walsh coefficients to collision density

Let f be the indicator of Hamming weight L/2. Under uniform Fourier normalization its constant coefficient is p_0=binom(L,L/2)/2^L. By permutation symmetry, coefficients of equal degree are constant. For a balanced vector x, summing (-1)^(w·x) over w of degree k is the coefficient of z^k in (1−z)^(L/2)(1+z)^(L/2). Hence the sum of absolute coefficients of f over all Walsh characters is exactly p_0·2^(L/2). Fourier expansion and the conditional bound prove the claim (and could subtract the constant term to slightly improve it).

For the alternate experiment that samples the **entire** length-n tape uniformly without consecutive ones, the probability of having a distinct last-zero partner is exactly
`[2 F_(2KL+2)/F_(n+2)] p_(L,K)`,
where F_0=0,F_1=1. Each successful common background yields exactly two tapes, and a path of m sites has F_(m+2) independent sets. At fixed L and large K this tends to 2 φ^(−L−1) p_0. The exponentially small probability of seeing the alternating run in an unconditional tape is distinct from the order-L^(−1/2) probability that a *given* hidden run balances.

The literal Pascal-column DP below gives conditional probabilities 0.345455 at n=13, 0.246517 at n=25, and 0.174265 at n=49; the respective binomial limits are 0.375, 0.2734375 and 0.196381 to six decimals. It checks the displayed bound in exact integer arithmetic. This is a conditional-separation argument like the earlier Rule 30 parity work, but the fair local inputs are replaced by the guarded path's at-most-five local configurations. No claim transfers to actual prime-started Gilbreath rows.

## Replay

```js
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function choose(n,k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;}
function audit(L,K){
 const N=1<<L,H=2*K;let z=Array(N).fill(0n),o=z.slice();z[1]=1n;
 for(let i=0;i<H*L;i++){
  let c=0;for(let j=1;j<=L;j++){const r=H*L+j;if((i&r)===i)c|=1<<(j-1);}
  const nz=z.map((v,a)=>v+o[a]),no=z.map((_,a)=>z[a^c]);z=nz;o=no;
 }
 const v=z.map((a,i)=>a+o[i]),all=v.reduce((a,b)=>a+b,0n);
 const good=v.reduce((a,b,i)=>a+(pop(i)*2===L?b:0n),0n);
 const central=choose(L,L/2),den=1n<<BigInt(L);
 const diff=good*den-all*central,abs=diff>=0n?diff:-diff;
 if(abs*5n**BigInt(K)>all*central*3n**BigInt(K)*(1n<<BigInt(L/2)))throw Error([L,K]);
 return {L,K,n:1+L*(2*K+1),p:Number(good)/Number(all)};
}
for(const L of [4,8,16])for(const K of (L===16?[1,3]:[1,3,7,15,31]))console.log(audit(L,K));
```
