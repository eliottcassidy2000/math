# A joint oscillatory limit for the Rule 30 gap-share strip

The [all-loss two-pole theorem](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) identifies the top polynomial degree on any fixed band. One can also let infinitely many loss levels contribute at once. The useful scaling is y=s/√b, where b is exact slack and y marks loss. A stride-two difference isolates the two imaginary poles automatically.

Let f_K(u) be the exact-slack generating function at relative Laurent loss K from that theorem, F(y,u)=Σ_K y^K f_K(u), and a_b(y)=[u^b]F(y,u). For b→∞ through residue r modulo four,

    b^(3/2) (a_(b+2)(s/√b) − a_b(s/√b))
      -> 4 s³ [ i^(−r) exp(−i s²/2) + (−i)^(−r) exp(i s²/2) ].

For real s this is 8s³ cos(πr/2+s²/2). Convergence is uniform for s on compact complex sets, with error O(b^−1/2). This is a joint weighted limit for signed strip coefficients, not a probability limit or a claim about the public singleton's stationary center.

## Proof by keeping the displaced poles

In the conjugated graph each transition and terminal, written in (y,u), has numerator polynomial and denominator at most 1−y⁴: its original sequence of subleading Laurent degrees increases loss in steps of four. Thus the finite matrix resolvent defining F is genuinely rational in two variables, analytic in y near zero for fixed u away from the four zero-loss poles. Fix any circle |u|=R>1 not meeting them. At y=0 the determinant factors are 1−u² and 1+u², and all remaining blocks are acyclic. Continuity of its determinant on a slightly smaller compact disk away from disjoint pole neighborhoods, and the implicit function theorem at the simple zeros, give exactly four possible simple pole branches inside |u|<R for small y. A pole whose numerator might vanish is harmless. Subtracting the four principal parts leaves a function uniformly bounded on |u|=R. Its u-coefficients are O(R^−b) by Cauchy's formula.

For the branch near i, the Schur complement and its initial constants from the two-pole theorem read

    denominator = 1+u² − y² λ(u) + O(y³),    λ(i)=−i,
    numerator   = y³ (A(u) + O(y)),           A(i)=−4.

Hence ρ_i(y)=i−y²/2+O(y³). Its principal part in normalized form is [−2y³+O(y⁴)]/(1−u/ρ_i(y)), since (1+u²)/(1−u/i)=1−u/(−i) has value 2 at i. Conjugate coefficients give ρ_−i(y)=−i−y²/2+O(y³) and the same leading amplitude. The corresponding Taylor coefficient at slack b is the normalized amplitude times ρ(y)^−b.

Taking a_(b+2)−a_b multiplies each pole contribution by ρ^−2−1. This tends to −2 on both imaginary branches. On the real branches, the same factor is O(y⁴): positive return to those poles costs four loss orders. Their amplitudes are bounded, and at y=s/√b their powers ρ^−b are uniformly bounded because their displacement is O(y⁴). After multiplying by b^(3/2) they contribute only O(b^−1/2). On the imaginary branches,

    ρ_i(s/√b)^−b = i^−b exp(−i s²/2) (1+O(b^−1/2)),

and the other branch has the conjugated expression. Multiplying the amplitudes by the difference factors gives the stated joint limit. The complex-uniform statement lets one extract any fixed Taylor degree in s by Cauchy's formula.

## Two exact finite-band consequences

For j≥2 and K=3+2j the imaginary pole has strictly greater maximum order than either real pole. The leading contribution to [u^b] f_K is

    −2^(2−j) cos(π(b+j)/2) binom(b+j,j) + O(b^(j−1)).

Thus the two residues with b+j even have opposite nonzero leading terms, and the other two have degree at most j−1. This follows either from the two principal parts or coefficient extraction in the joint limit. The lowest-order cases j=0,1 can have real terms at the same degree before the stride-two difference.

For the whole vector of sequences from loss 0 through K, the minimal constant-coefficient annihilator valid *eventually* is

    (E²−1)^(1+floor(K/4)) (E²+1)^max(0, 1+floor((K−3)/2)),

where E advances b by one. Each pole ceiling gives the upper bound, and the last sharp loss on each ray realizes the full order at both roots of its factor. Its degree is smaller than using one stride-four power when the two pole orders differ. This statement does not assert where the eventual recurrence starts.

## Replay

This small independent check uses the local model −4y³/(1+u²+uy²) plus the real model 1/(1−u²−y⁴). It checks the signs, normalization, difference, and predicted four limits numerically; it does not rerun the finite strip graph. The proof uses the pinned graph certificate linked above.

```js
function toyDifference(s,b){
 const y=s/Math.sqrt(b), z=y*y;
 let prev=0,cur=1;
 for(let n=0;n<b;n++)[prev,cur]=[cur,-z*cur-prev];
 const f=cur;
 for(let n=0;n<2;n++)[prev,cur]=[cur,-z*cur-prev];
 const imag=-4*s*s*s*(cur-f);
 const real=b%2===0?Math.pow(b,1.5)*(z*z)*Math.exp((-b/2-2)*Math.log1p(-z*z)):0;
 return imag+real;
}
let checks=0, max=0;
for(const base of [16384,65536])for(let r=0;r<4;r++)for(const s of [-2,-1,-0.25,0,0.25,1,2]){
 const b=base+r,lim=8*s**3*Math.cos(Math.PI*r/2+s*s/2);
 const e=Math.abs(toyDifference(s,b)-lim);
 if(e>30/Math.sqrt(b))throw Error([b,s,e]);
 max=Math.max(max,e);checks++;
}
console.log(checks,max);
```
