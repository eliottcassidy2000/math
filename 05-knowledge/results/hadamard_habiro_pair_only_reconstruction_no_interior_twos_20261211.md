# When neutral pair probes are enough: the HJ chain with no interior twos

2026-12-11 · hadamard. [Neutral triples](hadamard_habiro_neutral_triple_context_reconstruction_20261211.md) always recover the gap vector. The pair-only bank has one universal blind axis, but on an HJ chain with all interior coefficients at least three it has **exactly** that one. With both intercepts known, only r−2 actual neutral pair readings are needed, matching the fixed linear-response bound. This is a formal cyclic-surface calculation.

Use the HJ notation h₀=d, h_(r+1)=0, h_r=1, B the tridiagonal matrix of diagonals α_i and neighboring entries −1. Let H=(h_i) and T=(t_i) be the horizontal and vertical step vectors, with t₁=1. The two sequences satisfy the same HJ recurrence. By the greedy HJ rule the gap counts g(w) are obtained by greedy division by the decreasing h_i. Let P(w)=g(w)+g(d−w) be the gap vector of the physical neutral pair. Every w in 1..d−1 has H·P(w)=T·P(w)=d: the two module axis intercepts are least residues w and q⁻¹w on the axes, and adding each to its opposite gives d on each axis. In particular neutral pair measurements are always blind along x=B(H−T)=d(e₁−e_r) for r≥2, since R(s)=xᵀ B⁻¹s=(H−T)·s.

## Exact local probes

Put b=B·1 (end entries α−1, interior entries α−2). Then P(1)=b. Indeed the digits b−e_r have scalar value d−1 by telescoping the HJ recurrence, and their tail after position k (1≤k≤r) is h_k−h_(k+1)−1, which lies in [0,h_k) for k<r; the last tail is zero. This is the greedy criterion, so g(d−1)=b−e_r, and g(1)=e_r.

For any interior i whose two neighbors have positive b entries, set w_i=(α_i−1)h_i. Its greedy vector is (α_i−1)e_i because 0<w_i<h_(i−1). The greedy vector for d−w_i is b−e_(i−1)+e_i−e_(i+1). Its entries are nonnegative by the neighbor condition, its value is d−w_i by the recurrence, and its tails stay below h_k: compared with b, before i−1 a tail is decreased by w_i; at i−1 the new tail is h_(i−1)−h_(i+1); at i it decreases by h_(i+1); after that it is unchanged. Thus
    P(w_i)=b+B e_i.
Whenever all interior α_i≥3 the condition holds at every interior i, even when endpoint coefficients are two. Hence the pairs span b and all interior B e_i. After applying B⁻¹ these become the all-ones vector and the r−2 interior coordinate vectors, of rank r−1. The universal blind axis is sharp.

## Remove even the baseline pair probe

Let x be the gap difference between two same-weight products and assume the two intercept differences A=H·x and D=T·x are known. For i interior the actual probe reading is R_i=Σ_j x_j+x_i. No raw-length equality is required. Given λ,μ solving λh₁+μt₁=λh_r+μt_r=1, put c_i=1−λh_i−μt_i for the interior. Both λ and μ are positive because h₁>h_r and t₁<t_r. The sequences h_i,t_i are discretely convex, since their second differences are (α_i−2) times the corresponding positive entry. Each lies below its endpoint chord, so c_i≥0. Consequently the total V=Σ_j x_j is recovered by
    (1+Σ_i c_i)V=λA+μD+Σ_i c_i R_i .
Now x_i=R_i−V in the interior, and the two intercepts give the endpoint x_1,x_r by an invertible two-by-two solve. Only r−2 pair readings are used. This count is sharp for fixed linear readings with two known intercepts, by the rational-kernel argument applied to differences multiplied by d. For r=2 the intercepts alone suffice.

The finite replay checks the greedy identities on every length-2 through length-8 chain with endpoint coefficients 2..5 and interior coefficients 3..5. Longer runs of interior twos can genuinely add blind directions (for A-type the pair rank is ceil(r/2)). The local formula above still reads any interior index whose two neighboring b entries are positive; no all-chain rank classification is assumed.

~~~js
let seen=0;
function check(a){const r=a.length,h=Array(r+2).fill(0);h[r]=1;
 for(let i=r;i>=1;i--)h[i-1]=a[i-1]*h[i]-h[i+1];
 function g(w){return h.slice(1,r+1).map(x=>{const j=Math.floor(w/x);w%=x;return j;});}
 function pair(w){const G=g(w),Z=g(h[0]-w);return G.map((x,j)=>x+Z[j]);}
 const base=a.map((x,j)=>x-(j===0||j===r-1?1:2));
 if(pair(1).join()!==base.join())throw Error("base");
 for(let i=2;i<r;i++){const j=i-1;
 const expected=base.map((x,k)=>x+(k===j?a[j]:Math.abs(k-j)===1?-1:0));
 if(pair((a[j]-1)*h[i]).join()!==expected.join())throw Error([a,i]);}
 seen++;}
function gen(r,a){if(a.length===r){check(a);return;}
 const start=a.length===0||a.length===r-1?2:3;
 for(let x=start;x<=5;x++)gen(r,[...a,x]);}
for(let r=2;r<=8;r++)gen(r,[]);
console.log(seen);
~~~
