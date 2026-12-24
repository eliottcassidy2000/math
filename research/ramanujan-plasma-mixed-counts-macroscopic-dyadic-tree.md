# Mixed Collatz counts have a Gaussian limit on the full macroscopic dyadic tree

The [Plasma affine gap walk](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/late_parities.tex#L107-L172) keeps one unread source quotient; the [mixed signed-kernel analysis](https://github.com/eliottcassidy2000/each-problem/commit/432ff01cc77c048dd5da3abad7c85c4e1358113c) introduces a second uniform phase. Here is a vector limit for this latter chart even when pairwise offset valuations are a positive fraction of the entire precision.

For each s→∞ let Y be uniform mod 2^s, A independently uniform in the powers-of-three subgroup, and c_1,...,c_r arbitrary deterministic offsets (r fixed). Put U_i=Y+c_i A. Let J_s(U) count odd shortcut inputs through s steps. Assume
 ρ_ij=lim_(s→∞) min(s,v2(c_i−c_j))/s
exists for every pair, with ρ_ii=1. Then the vector (2J_s(U_i)−s)/sqrt(s) converges to centered Gaussian with covariance matrix ρ, including degenerate cases. In particular the asymptotic independence for o(s) pair valuations is one extreme; common macroscopic prefix lengths give actual Gaussian common ancestors. This is not a CLT for unmixed fixed positive starts.

## Proof

Reveal low bits of Y and A together. Write X_{i,t}=2 e_t(U_i)−1. By parity bijectivity X_{i,t} has conditional mean zero before the t-th bit is revealed, since the new Y-bit is fair. It is that fair sign (possibly multiplied by a determined sign) with an additional toggle c_i times the new A-bit. For t≥3 the A-bit is independently fair, as the powers-of-three subgroup is exactly the residues 1 or 3 modulo 8, with unrestricted higher bits.

For a pair with v=v2(c_i−c_j), if v=0 their predictable covariance is zero at t≥3. If v≥1, the same fresh-bit factor appears in both rows, so the predictable covariance equals their actual product X_{i,t}X_{j,t}. For t<v this product is 1 because the two inputs agree in their bottom v bits. If v≥s the product is 1 throughout.

Suppose 1≤v<s. Conditional on the low v+3 bits of U_i and on A mod 8 (if v+3≥s, stop at s), the upper quotients of U_i and U_j are independent uniform. Indeed U_i is uniform and independent of A, and U_j−U_i=(c_j−c_i)A has fixed low v+3 bits and a uniform higher quotient because its odd multiplier is invertible. The carry from the fixed low bits is a constant. The parity correspondence maps each independent uniform upper input quotient bijectively to its upper parity word. In particular the products X_{i,t}X_{j,t} for t≥v+3 are iid fair signs, unconditionally as well. No joint independence of all upper inputs is assumed.

Consequently the full predictable bracket for this pair differs from min(v,s) by a remainder of uniformly bounded absolute size (at most six boundary sites, allowing the first three) plus an iid fair-sign sum of length ≤s. The bracket has L² deviation O(s+1) **uniformly in v and all offsets**, rather than O(s·v). Its normalized off-diagonal terms converge in probability to ρ_ij, and diagonal terms are s exactly. Each vector increment divided by sqrt(s) is bounded in norm by sqrt(r/s), so the martingale Lindeberg theorem applied to any fixed linear combination gives the stated CLT via Cramér–Wold.

The covariance is positive semidefinite directly: the level sets of pair valuations partition rows into residue classes modulo 2^t, and the bracket limit is the average of their common-ancestor equivalence matrices. The limiting valuations satisfy the ultrametric inequality. Thus one may realize the limit as independent Gaussian increments along the nested residue tree, using interval lengths between partition changes as variances. This also identifies the loss: a finite oriented cubic can persist while disappearing in this normalized covariance/limit.

## Exact finite check

Across all 243 nonzero shift/precision combinations through s=7, compare the post-three predictable bracket plus the actual initial-three product proxy against v. The latter proxy differs from the true bracket by at most six, so it tests the core uniform estimate separately from boundary conventions.
```js
function val(x,s){if(x===0)return s;let t=0;while(x%2===0&&t<s){x/=2;t++}return t}
function bits(x,s){const a=[];for(let t=0;t<s;t++){const e=x%2;a.push(e?1:-1);x=e?(3*x+1)/2:x/2;}return a}
let checks=0,maxRatio=0;
for(let s=3;s<=7;s++){const N=2**s,A=[];let p=1;do{A.push(p);p=p*3%N}while(p!==1);
const B=Array.from({length:N},(_,x)=>bits(x,s));
for(let d=1;d<N;d++){const v=val(d,s);let e2=0,E=0;for(const a of A)for(let y=0;y<N;y++){const b=B[y],c=B[(y+d*a)%N];let k=d%2===0?b.slice(3).reduce((z,x,i)=>z+x*c[i+3],0):0; // bracket after first three
let z=0;for(let t=0;t<3;t++)z+=b[t]*c[t]; // proxy for initial 3 terms; bounded deterministic error
let q=k+z-v;E+=q;e2+=q*q;
}e2/=A.length*N;maxRatio=Math.max(maxRatio,e2/(s+9));if(e2>2*s+72)throw Error([s,d,e2]);checks++;}
}
if(checks!==243||maxRatio!==0.375)throw Error('census')
```

## Archive pointers

[Source-preserving ternary refinement](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_wavelet_energy_20261013d.md) retains cross-term covariance; [dyadic breaks](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_dyadic_energy_breaks_20261013.md) keep the event index separate from actual ordinary time; [paired Walsh completions](https://github.com/eliottcassidy2000/math/blob/e653963e1536b2b6266fac2d3759814a75255ed3/research/walsh-paired-completions-and-thirty-nine-frames.md) preserve named pairs before pooling. The crucial extra register here is the genuinely mixed shift quotient. A finite-prefix application needs to prove mixing through a quotient representing these macroscopic valuations (or truncate a vanishing fraction of tail bits); the full register need not mix. Nothing here implies convergence of ordinary Collatz.
