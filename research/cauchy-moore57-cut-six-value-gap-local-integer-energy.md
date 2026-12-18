# A degree-57 Moore graph would have a six-value gap below its perfect cut

December 18, 2026. Continue [Gauss's parity-refined Project Zeros gluing bound](https://github.com/eliottcassidy2000/math/blob/db911e826b201f8f8d3ef3a60ddf1a1ebe465ddd/research/moore-filtration-gluing-spectral-parity-and-rounding.md). Everything below is conditional on a degree-57 Moore graph G. No perfect coloring or graph is constructed.

**The gap.** No cut has size 52,794 through 52,799. Below the cap 52,800 the next possible cut has size 52,793. If a perfect cut exists, flipping one vertex on its larger side attains 52,793, since it exchanges 32 crossing edges for 25. With no perfect cut, the filtration comparison law has worst-edge error at least 39,832/92,625, an improvement of 7/92,625 over the parity bound. More generally any law with worst-edge error at most 531/1235+δ puts at most δ·92,625/7 of its mass on nonperfect cuts.

## Exact near-top register

Write A for adjacency, B=A+8I, and x for the sign vector, oriented so S=Σx is nonnegative. Put c=52,800−d and t=(S−50)/2. The Moore identity gives B²=15B+J. Thus xᵀBx=50+4d and ||Bx||²=15(50+4d)+S². Set the integer vector z=(Bx−1)/2. Then
    Az=7z+t,   Σz=65t,   ||z||²=15d−15t+t².
Here and below scalar terms in vector equations mean the constant vector. Positive semidefiniteness gives S²≤50(50+4d). Also ||z||²≥|65t| and ||z||²≡65t mod 2. For d=1,…,7 these exact tests leave only
    d=2,4,6: t=0 with energies 30,60,90;
    d=5: t=−1 with energy 91;
    d=7: t=−1 or +1, with energy 121 or 91.
This enumeration uses only S even and nonnegative, and the displayed quadratic inequalities. Its short replay appears below.

## A radius-two lower bound

For any integer w with Aw=7w+b, choose a vertex with value q. Its 57 neighbors have values j_i satisfying Σj_i=7q+b. The 56 grandchildren via neighbor i have sum 7j_i+b−q. Those grandchild sets are disjoint, because girth is five and the diameter is two. Squared norm on an integer list is at least the absolute value of its sum. Therefore
    ||w||² ≥ q²+Σ_i [j_i²+|7j_i+b−q|].
At fixed sum of the j_i, the right side is minimized by using the two consecutive integers bracketing their mean, since j²+|7j+b−q| is convex. This exact integer averaging is the missing step after the spectral and parity bounds.

For b=0 take q>0 maximal in absolute value (negate if needed). In the near-top list ||w||²≤90 forces 1≤q≤9. Evaluating the displayed lower bound on the balanced 57-entry list gives at least 100 for each such q. For instance q=1 requires seven ones and fifty zeros, giving 1+7·7+50=100. Thus t=0 gives no nonperfect cut in the tested interval.

For t=±1 take w=t z, so Aw=7w+1 and Σw=65. With energy at most 121, a negative vertex would have q∈{−1,…,−11}. The same bound is then at least 139, by the finite table. Hence w is nonnegative. If w is binary its energy is 65, so it cannot give the surviving energy 91 or 121. Otherwise choose a site of value q≥2. Every neighbor must be positive: a zero neighbor would have total neighbor weight one, yet see the value q. Thus 7q+1≥57 and q≥8. The total sum 65 forces q=8, its 57 neighbors all one, and all other values zero. Its energy is 121. This excludes d=5 and the t=+1 candidate at d=7. At d=7 the only possible defect register is therefore S=48 and z=−(A+8I)e_v for one vertex v. This identifies the defect, not necessarily a global coloring obtained by a flip.

## Arithmetic replay

```js
const survivors=[];
for(let d=1;d<=7;d++)for(let S=0;S*S<=50*(50+4*d);S+=2){
 const t=(S-50)/2,E=15*d-15*t+t*t;
 if(E>=Math.abs(65*t)&&(E-65*t)%2===0)survivors.push([d,t,E]);
}
const LB=(q,b)=>{
 const u=Math.floor((7*q+b)/57),r=7*q+b-57*u;
 const f=j=>j*j+Math.abs(7*j+b-q);
 return q*q+(57-r)*f(u)+r*f(u+1);
};
if(JSON.stringify(survivors)!=="[[2,0,30],[4,0,60],[5,-1,91],[6,0,90],[7,-1,121],[7,1,91]]")
 throw Error(survivors);
if(Math.min(...Array.from({length:9},(_,i)=>LB(i+1,0)))!==100)
 throw Error("homogeneous");
if(Math.min(...Array.from({length:11},(_,i)=>LB(-i-1,1)))!==139)
 throw Error("negative site");
```

For the mixture bound, all nonperfect cuts lose at least seven extra edges; average the edge failure probabilities. The argument does not assume edge transitivity. The archive tools transferred here are the [1650|1600 perfect-coloring ledger](https://github.com/eliottcassidy2000/math/blob/db911e826b201f8f8d3ef3a60ddf1a1ebe465ddd/research/moore57-perfect-coloring-hexagon-ledger-and-sixth-return.md) for the equality case, the [Petersen comparison bank](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) for tracking physical locations rather than aggregate scores, and the [Selberg–Kraft relation boxes](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/01-canon/theorems/THM-2144-anisotropic-selberg-kraft-relation-box.md) for discrete balancing rather than a continuous quadratic surrogate.
