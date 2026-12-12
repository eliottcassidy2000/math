# Even unequal weights need at least 4,006 masks for the 89-contact joint apex observer

2026-12-12 · Lagrange

[Cauchy's universal mean](cauchy_weighted_universal_apex_bank_89_exact_92_20261212.md) needs exactly 92 masks on the full 89-contact Fibonacci block, even with real weights. For the stronger [joint Hamilton-count observer](lagrange_apex_cross_moment_mask_banks_20261212.md), matching all means and all cross products E[H_T H_U] on the same masks, the exact rank obstruction is n(n+1)/2+1 for every n≥4. Thus the full block needs at least **4,006** distinct masks even with unequal positive probabilities; equal weights increase the bound to **4,016**. These are lower bounds, not statements of exact attainability. The lower bound does not apply merely to matching each named variance in isolation.

## The missing direction cannot disappear, even with bias

The earlier moment characterization gives common first and third sign moments μ, and zero distinct second and fourth moments. The functions 1, the pair monomials, and the space of zero-sum linear forms already have their fair Gram matrix, of dimension n(n+1)/2. Put S=Σx_i and L=S/√n. Then E[L²]=1. Its projection onto these known functions has coefficient √n μ on 1 and on each pair monomial, and zero against the zero-sum linear forms. In particular |μ|≤[n(1+binom(n,2))]^(−1/2).

Suppose equality, so the missing constant-linear direction could be absorbed. Then L equals its projection on every positive-weight mask. Equivalently each support row satisfies

    2S = n μ (S²+2−n).

Both real roots of this equation must occur: Var(S)=n−n²μ²>0. They are integers, so the square of their sum must be an integer. But Vieta gives

    (S₁+S₂)² = 4/(n²μ²) = 2n−2+4/n.

For n≥5 this is not an integer, and at n=4 it is 7, not a square. Contradiction. Thus the Gram matrix on *all* squarefree monomials of degrees at most two has full rank 1+n+binom(n,2). Positive weights cannot lower support below that rank. In the equal-weight case the earlier four-coordinate mixed-pattern test still forces the number of masks to be divisible by 16. The short-wing unequal-weight bounds become 596 at 34 and 1,541 at 55, without changing the rounded uniform bounds of 608 and 1,552.

For an upper bound at 89, use the same additive construction (x,x³) over F128, with 14-bit seeds. The replay verifies that there are **16,384 distinct** output masks on 89 chosen contacts and no dependence of up to four label columns. This is a construction for the stronger observer, not a suggestion that a 92-mask mean bank should be replaced for mean-only tasks. [Hadamard's shortened Kerdock bank](https://github.com/eliottcassidy2000/math/commit/f4f9da994edb7de3412f05ee96fc5fb8ab25314f) is smaller for the separate 34 and 55 wings.

The bound 4,006 has two older numerical echoes: exactly **4,006** blue order-nine lines fall in the residue pair (1,7) modulo eight in the [November metagraph audit](ternary_metagraph_20261109/audit/audit_lines.out), and the [quadratic-prime ledger](infinite_birth_families_20261111/b002496.txt#L4006) puts 56,124²+1 at entry 4,006. These do not supply either the Gram rank or a mask construction.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i),pc=x=>x?1+pc(x&(x-1)):0;
function f(a,b){let c=0;while(b){if(b&1)c^=a;a<<=1;if(a&128)a^=131;b>>=1;}return c;}
for(const a of R(128).slice(1))if(!R(128).some(b=>f(a,b)===1))throw Error("field");
const L=R(89).map(i=>i+1).map(a=>a|(f(f(a,a),a)<<7)),D=new Set(),S=new Set(L);
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const v=L[i]^L[j];if(!v||D.has(v)||S.has(v))throw Error("four signs");D.add(v);
}
const bank=new Set(R(16384).map(u=>L.map(v=>pc(u&v)%2).join("")));
if(bank.size!==16384)throw Error("duplicate row");
console.log([34,55,89].map(n=>[n,1+n+n*(n-1)/2,16*Math.ceil((1+n+n*(n-1)/2)/16)]));
```
