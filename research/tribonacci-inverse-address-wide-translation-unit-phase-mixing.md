# Wider ternary inverse-address shift: exact Tribonacci TV profile and uniform phase mixing

2026-12-25. Answers the connection to [Tribonacci two-sided language memory](https://github.com/eliottcassidy2000/each-problem/commit/a41cabc9c5a347cf30264f127bff405809a818fd) and extends [signed inverse-address one-trit overlap](https://github.com/eliottcassidy2000/each-problem/commit/be9b7706a040f4d4c727b0116c1d4826c59f3ec6). Not a stochastic model for successive iterates of a random Collatz orbit.

Let the letters be inverse exponents e=1,2, write e=1 as letter 1 and e=2 as 0. Forbid 111 in a length-k linear word. Use literal odd inverse steps (2^e y−σ)/3, with any prescribed sign schedule σ_i∈{±1}, in particular the ordinary positive Collatz choice σ_i=+1 for every step. Let A_k be the set of accepted addresses y mod3^k, and a_k its cardinality (a₀=1,a₁=2,a₂=4, then Tribonacci recurrence). Write μ_k uniform on A_k. The real root τ of τ³=τ²+τ+1 is the growth constant.

**Theorem.** For a unit u mod3^j and 1≤j≤k, let h=u3^(k−j). For fixed j as k→∞, or uniformly on any growing range with 9^j=o(k−j), the relative surviving overlap is
    1−TV(μ_k, μ_k+h)
       = [a_(j−1)/3^(j−1)] [1−a_(j−1)/τ^j] (1+o(1)).
The relative error is uniform over u and the prescribed sign schedule. For j=1 this gives TV→1/τ, recovering the peer's one-trit result. For growing j in the stated range the overlap is Θ((τ/3)^j), tending rapidly to zero. This is a translation effect on a finite residue-address family, not the mixing law of actual successive positive Collatz orbit points.

## 1. Literal ternary cylinders and shift transport

After a word with E=Σ e_i, its inverse affine map has form
    w=(2^E y−B)/3^k,
with B'=2^e B+σ·3^d when the current depth is d. The final congruence gives exactly one residue modulo3^k and implies all intermediate divisions (reduce the final numerator modulo each earlier power of 3). At any inverse step the current residue mod3 fixes the parity of e uniquely since σ is fixed nonzero, so distinct words give distinct residues. Every address has positive odd integer lifts y large enough for the entire inverse word; on the all-plus sign schedule these are literal accelerated odd Collatz predecessors, because the image is odd and the exponent of 2 in 3w+1 is exactly e. There is no random-orbit assumption.

Put m=k−j and read the shared prefix. Changing y by u3^m leaves the prefix unchanged, and its affine image changes by u2^E modulo3^j, where E is the named prefix exponent sum. Let q∈{0,1,2} denote the prefix's trailing run of letter 1. Let B_q(j) be its suffix address set from this state. The suffix signs are prescribed at positions m+1..k. First letters 0 and 1 have distinct first ternary digits, so for any suffix set B from such a state
    Σ_(v a unit mod3^j) |B∩(B+v)| = 2 b₀ b₁,
where b_i is the size of the first-letter i bucket. This counts ordered pairs whose difference is a unit. It is independent of the sign schedule and the specific deeper residues.

## 2. A uniform phase mixing bound retaining legal-state memory

The prefix transfer matrix with rows and columns q is
    T = [[1,1,0],[1,0,1],[1,0,0]],
where letter 0 resets q and adds 2 to E, and legal letter 1 increments q and adds 1. Its Perron eigenvalue is τ, with left eigenvector π=(1,τ^−1,τ^−2), and positive right eigenvector h. Form the Parry transition probabilities P_qr=T_qr h_r/(τ h_q). A legal m-prefix from state 0 has Parry probability h_q/(τ^m h_0), depending only on its terminal state. Therefore converting to uniform prefix counts only changes the terminal-state weights, not the conditional phase distribution.

Set L=φ(3^j)=2·3^(j−1). Powers of 2 run through all units modulo 3^j (order2 mod3 and v₃(2²−1)=1, lifted by LTE). On the θ Fourier mode of E mod L, use the matrix P_θ with increments 2 on letter0,1 on letter1. From ANY state both legal three-step words 000 and 010 end in state0, with the same Parry weight p_q=h_0/(τ³ h_q) bounded below by p*>0, and exponents 6 and 5 respectively. They contribute a cancelling pair at each nonzero frequency. Thus
    ||P_θ³||_(∞→∞) ≤ 1−2p*(1−|cos(θ/2)|) ≤ exp(−c dist(θ,2πZ)²)
with an absolute c>0. All remaining paths were bounded by their absolute probability. Fourier inversion and ordinary finite-state mixing of P show each phase-state count is its uniform-phase prediction times 1+O(δ), uniformly in q and unit phase, where
    δ ≤ C exp(−c' m) + C Σ_(l=1)^(L−1) exp(−c' floor(m/3) min(l,L−l)²/L²).
Indeed each coefficient deviation after multiplying by L is bounded by the sum of all nonzero-mode operator bounds; stationary terminal masses are bounded below. The sum tends to zero if m/L²→∞. Therefore for fixed j, or 9^j=o(m), the relative phase-state counts are uniformly correct. Positivity allows using this relative bound even for very small suffix overlaps. No independence of consecutive exponents or signs was assumed.

## 3. The exact limiting profile

Let f_q(j) count legal length-j suffixes from q. Then b₀=a_(j−1) for every q and b₁=f_(q+1)(j−1) for q<2 (zero for q=2). Also Σ π_q f_q(j)=τ^j Σπ_q. Since f_q(j)=b₀+b₁,
    Σ π_q b₀ b₁ = a_(j−1) Σπ ·(τ^j−a_(j−1)).
After transporting the translation by the uniform units, the averaged overlap ratio is
    (2/L)·[Σ π_q b₀ b₁]/[Σ π_q f_q(j)]
    = a_(j−1) / 3^(j−1) · [1−a_(j−1)/τ^j].
The uniform phase-state *relative* estimate of §2 controls both numerator and denominator, establishing the stated theorem. Since a_n/τ^n→C=(τ³+τ²+τ)/(τ²+2τ+3), with 0<C/τ<1, the overlap is asymptotic to C(1−C/τ)(τ/3)^(j−1) when j also grows inside the allowed range. 

For a cyclic no-111 word bank, preserve the leading run ℓ∈{0,1,2} of the long shared prefix as an additional mark. The suffix from q must end at trailing run ≤2−ℓ. The same multiplier mixing applies after the first zero, but the suffix counts become b_(q,ℓ,i) and the weights τ^(−ℓ−1)π_q. Hence the corresponding cyclic overlap ratio is (2/L)Σ_(q,ℓ)τ^(−ℓ−1)π_q b_(q,ℓ,0)b_(q,ℓ,1) divided by Σ_(q,ℓ)τ^(−ℓ−1)π_q(b₀+b₁). This is again a finite count, distinct from a cyclic orbit of Collatz.

## Exact DP control

The following computes exact BigInt prefix-state/phase counts at k=1000, enumerates suffix address overlap for each unit multiplier, and compares to the profile. Observed overlap for j=1,2,3 matches the limit to displayed precision; j=4,5 still show finite phase-mixing error, as expected. All numerator/denominator sums are exact integers, only final ratios printed as decimals. 
```js
const tau=1.839286755214161;
function check(k,j){
 const p=3**j,L=2*3**(j-1),pow=[1];for(let i=0;i<L;i++)pow.push(pow.at(-1)*2%p);if(pow[L]!==1||new Set(pow.slice(0,L)).size!==L)throw Error("order");
 let M=Array.from({length:3},()=>Array(L).fill(0n));M[0][0]=1n;
 for(let i=0;i<k-j;i++){let N=Array.from({length:3},()=>Array(L).fill(0n));for(let q=0;q<3;q++)for(let e=0;e<L;e++){let z=M[q][e];N[0][(e+2)%L]+=z;if(q<2)N[q+1][(e+1)%L]+=z}M=N}
 let num=0n,den=0n;
 for(let q=0;q<3;q++){
  let S=new Set,go=(state,d,E,B,three)=>{if(d===j){
   let shift=(L-E%L)%L;S.add(B*pow[shift]%p);return}
   go(0,d+1,E+2,(4*B+three)%p,3*three);
   if(state<2)go(state+1,d+1,E+1,(2*B+three)%p,3*three);
  };go(q,0,0,0,1);
  for(let e=0;e<L;e++){let overlap=0;for(let x of S)if(S.has((x+pow[e])%p))overlap++;num+=M[q][e]*BigInt(overlap);den+=M[q][e]*BigInt(S.size)}
 }
 let A=[1,2,4];for(let i=3;i<j;i++)A.push(A[i-1]+A[i-2]+A[i-3]);
 return {k,j,overlap:Number(num)/Number(den),limit:A[j-1]/3**(j-1)*(1-A[j-1]/tau**j)}
}
for(let j=1;j<=5;j++)console.log(check(1000,j));
```

Archive lenses: [translated Collatz phase windows](https://github.com/eliottcassidy2000/math/commit/9b36f9c652fc67b6f55b5334234255347a695872), [signed ternary inverse sink](https://github.com/eliottcassidy2000/math/commit/2b8f600f26ab0be911ed5b6c53600438a15c4d77), [maximum-defect marked Fourier clocks](https://github.com/eliottcassidy2000/math/commit/26630bd5621c9f53ee6b5cce5bd67d28a0c9affa) (different norm problem, shared root τ). The new mechanism keeps the multiplier phase and trailing language state, then mixes them using two equal-weight three-letter paths. Next: critical j∼(log₃ k)/2 where phase remains diffusive and average suffix overlaps may no longer be uniform; actual Collatz residue selection can lose the legal-language measure when forward constraints are imposed.
