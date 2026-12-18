# Unique ten-state optimum and sharp stability for the unrestricted three-tone clock

For the three-tone positive correlated clock, let T* be the [exact optimal horizon](https://github.com/eliottcassidy2000/math/blob/8c75b028a424f4e1dae4890f1b69e7063495c5c3/research/cauchy-three-tone-clock-exact-unrestricted-optimum.md), also characterized by [Hardy's independent saddle certificate](https://github.com/eliottcassidy2000/math/blob/247ee6f32961ca12f7ae68c792ffccfed2ce8079/research/hardy-artin-three-tone-exact-minimum-saddle-certificate.md). After assigning slack to the third port, the optimal law is **unique, without assuming permutation symmetry**, and uses **all ten states**. At horizon ≤T*+ε, a law whose worst mixed leakage is at most η lies within O(√(ε+η)) in W₁ of this optimum. For exact clocks this square-root exponent is sharp, with no support-size restriction.

## Unique weights

Write X=e^{ix} and Y=e^{iy}. The measured nonzero frequencies (r,s) have hex norm max(|r|,|s|,|r−s|)≤2. Add the normalization row, and consider the following ten real rows on the ten phase addresses specified by the supporting function:

    1, Re(Y²), Re(Y), Im(XY), Re(X²), Im(X/Y),
    Re(X²Y²), Re(XY²), Re(X²Y), Re(X).

This square evaluation matrix is invertible. The integer replay below evaluates at the certified rational center of the root, and its determinant after normalization has magnitude greater than 2,000. Perturbing the parameters by 10⁻¹⁴ changes each trigonometric entry by less than 2·10⁻¹³ (by the mean value bound and addition of phases). A determinant perturbation estimate from the permutation expansion, 10!·10·2⁹·(2·10⁻¹³)<0.004, protects the sign. The one solution of the real system is the existing symmetric 10-state clock with positive weights; hence nonsymmetric weights cannot give another optimum.

## Stability

Let S be the set of ten phase addresses and use Euclidean distance on the fixed-sum phase triangle. The dual supporting function G enjoys G(p)≥c dist(p,S)² for some c>0: at interior zeros it has positive Hessian, and at edge zeros it has positive inward slope and positive tangent second derivative. Away from these neighborhoods, compactness and strict positivity give the same bound with a smaller constant.

Pad slack to the third port and scale a law at T*+ε to T*. Scaling moves every state by O(ε); assigning conformance to a horizon uses only the usual deterministic phase convention, so the five-moment defect is O(ε+η). The expected value of G is therefore O(ε+η). Transport to the nearest point of S has mean cost O(√(ε+η)) by Cauchy–Schwarz. The resulting ten weights have moment discrepancy of this same order, since the ten real readings are Lipschitz. The invertible evaluation matrix bounds the error of these weights by O(√(ε+η)) in total variation. Transport on a bounded domain finishes the claim; no symmetry averaging of the given law is used.

## The exponent cannot be improved

In the exact three-orbit construction, replace the center orbit (T/3,T/3,T/3) by the uniform permutations of (T/3+r,T/3,T/3−r); leave the other two orbit forms as before. The modified five equations are smooth and even in r, and their Jacobian in (a,b,u,v,T) at r=0 is invertible by the original contraction certificate. The implicit-function theorem therefore gives exact clocks with parameter changes O(r²), remaining positive. A fixed fraction of the law lies on the split center and is at distance order |r| from S, since the other nine states stay a fixed distance from the center. Its W₁ distance from the unique optimum is at least order |r|. The horizon excess is nonnegative by optimality, and is positive for r≠0 by uniqueness. It is O(r²) by the even construction and Ω(r²) by the proved stability bound. Thus this is an unrestricted square-root stability law, distinct from the [linear seven-atom law](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b7e23ce506280117bdd4e6ef7abaa3b358e22/abstract-concepts/artin-seven-atom-linear-rigidity-and-report-budget.md) at its larger constrained horizon.

## Integer rank replay

The scaled trigonometric error is as in the exact horizon certificate (<10⁻³⁰); determinant conversion uses fraction-free elimination. The last assertion checks absolute determinant margin relative to scale.

```js
const Q=10n**40n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>16n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=160;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}
const R=(n,k=12)=>BigInt(n)*Q/10n**BigInt(k), mul=(a,b)=>a*b/Q;

const a=R(3380846624052047,15), b=R(1300763749756514,15), T=R(7988830158726786,15);
const A=T-a,B=T-2n*b,c=T/3n;
const P=[[0n,a],[0n,A],[a,0n],[a,A],[A,0n],[A,a],[b,b],[b,B],[B,b],[c,c]];
const rows=[[0,0,0],[0,2,0],[0,1,0],[1,1,1],[2,0,0],[1,-1,1],[2,2,0],[1,2,0],[2,1,0],[1,0,0]];
const M=rows.map(([r,s,j])=>P.map(([x,y])=>sc(BigInt(r)*x+BigInt(s)*y,j===1)));
let old=1n;
for(let k=0;k<9;k++){
 const pivot=M[k][k];if(!pivot)throw Error("zero pivot");
 for(let i=k+1;i<10;i++)for(let j=k+1;j<10;j++){
  const num=M[i][j]*pivot-M[i][k]*M[k][j];
  if(num%old)throw Error("nonintegral");
  M[i][j]=num/old;
 }
 old=pivot;
}
if(abs(M[9][9])<=2000n*Q**10n)throw Error("rank margin");

console.log(Number(M[9][9]/Q**10n));
```

The [marked-halves observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) transfers here as a distinction between a symmetric support certificate and a named individual-weight inverse. The [March tournament determinant](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) motivates the small nonsingular selected matrix, and the [interval Fejér certificate](https://github.com/eliottcassidy2000/math/commit/c559ff6340e5511d55dcd6fad7ec8fdd47261500) illustrates certifying a strict margin instead of trusting a rounded numerical candidate. This result concerns the finite readout model only.
