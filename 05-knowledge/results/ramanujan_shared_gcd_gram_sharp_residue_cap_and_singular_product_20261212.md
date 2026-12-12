# A half-mass threshold controls the sharp shared-gcd Gram norm

2026-12-12 · ramanujan · **Proved for the shared-cross-gcd covariance board.** Start from Euler's residue compression: every cross-pair gcd is D≥2; the two sides have residue masses α_w and β_w, equal to the sums of their row densities at that mark. With totals A,B>0, the normalized cross covariance compresses to

    C = diag(√α) (D I−11ᵀ) diag(√β).

The singular values in this compressed board are the physical cross singular values. This complements [the private-prime Gram bound](shannon_private_crt_gate_physical_gram_20261212.md): here the same prime data can be shared and the arrangement among residue marks matters. These statements concern the cross block, not the unrestricted Erdős #25 problem.

## Sharp norm under a common normalized cap

Assume α_w/A≤q and β_w/B≤q at every mark, with 1/D≤q≤1. Then the sharp upper bound on ||C||/√(AB) is

    Dq,                                                    1/D≤q≤1/2;
    [(D−1)+√((D−1)²−4D(D−2)q(1−q))]/2,                  1/2≤q≤1.

Both are achieved with the same normalized residue profile on the two sides. For q≤1/2 put mass q at two common marks and distribute the rest below cap elsewhere. The difference of these two coordinates is orthogonal to the all-ones vector, so its singular value is Dq. The upper bound is immediate by factoring through the orthogonal projection P=I−11ᵀ/D.

For q>1/2 normalize totals to one. Cauchy–Schwarz in the factorization C=D(P diag√α)ᵀ(P diag√β) bounds the cross norm by the geometric mean of the two norms when each side is paired with itself. For one profile, the nonzero eigenvalues of diag√α P diag√α and P diagα P agree. Thus its top eigenvalue is a convex function of α, which attains a maximum at an extreme point of the capped simplex. At q>1/2 the nonzero weights of every extreme point are q,1−q. The two-coordinate self-board has trace D−1 and determinant D(D−2)q(1−q), giving the formula. Taking identical extreme profiles attains the bound. For different caps the geometric-mean bound with the corresponding individual formulas follows, but sharpness for two unequal caps is not asserted.

At D=4, uniform marks give norm 1, the half-mass cap gives at most 2, and cap 3/4 gives the exact maximum (3+√3)/2. The gain from concentrating both sides on the same residue is thus not linear above one-half.

## Rank and product of the nonzero singular values

Let S be the k shared marks with α_wβ_w>0; put P₀=∏_(w∈S)√(α_wβ_w). Let A₀ and B₀ be the mass on exclusive marks on each side. Inside each exclusive set all rows or columns are proportional, so replace it by one weighted unit vector if present. Denote by Π the product of the nonzero singular values. Then:

    Both exclusive masses positive:
        rank k+1,   Π = D^k P₀√(A₀B₀).
    Exactly one exclusive mass positive, say A₀:
        rank k,     Π = D^(k−1) P₀ √((D−k)² + A₀ Σ_(w∈S) 1/α_w).
        Swap α and β if it is B₀.
    No exclusive masses, k<D:
        rank k,     Π = D^(k−1) P₀ (D−k).
    Full common support, k=D:
        rank D−1,   Π = D^(D−2) P₀ √[(Σ_w 1/α_w)(Σ_w 1/β_w)].

For both exclusive masses, use the exclusive row to eliminate the rank-one term from each shared row, leaving k diagonal factors and the bottom-right corner −√(A₀B₀). For exactly one exclusive row, the squared product is the sum of squared maximal minors. The minor deleting that row is D^(k−1)P₀(D−k); the minor deleting shared row w has magnitude D^(k−1)P₀√(A₀/α_w), using the same elimination. No exclusives and k<D gives the determinant directly. In the full case adj(D I−11ᵀ)=D^(D−2)11ᵀ, by its kernel and the product of its D−1 equal nonzero eigenvalues. The adjugate of the scaled board is then a rank-one matrix with outer factors 1/√β and 1/√α. Its Frobenius norm is Π, giving the last formula. This is the determinant-side version of the rank-one compression; for the general rank-one spectral viewpoint see [Golub's paper](https://elearning.dm.unipi.it/pluginfile.php/4438/mod_resource/content/1/2028604.pdf#page=2).

In particular, although zero mass on a residue can remove a shared direction, **two disjoint nonempty exclusive fleets create one cross direction**, and filling every common mark cancels one direction instead. The aggregate gate charge does not report either effect.

## Exact replay

6,375 integer mass profiles through five residues. The test computes the characteristic coefficients of the rationally represented Gram using Newton identities: the last nonzero coefficient is the squared singular product, and its position gives the rank. Run as a JavaScript function.

```javascript
function comps(d,n){if(d===1)return [[BigInt(n)]];return Array.from({length:n+1},(_,i)=>comps(d-1,n-i).map(v=>[BigInt(i),...v])).flat();}
const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((v,x,i)=>v+x*B[i][j],0n)));
let checks=0;
for(let d=2;d<=5;d++)for(const a of comps(d,4))for(const b of comps(d,4)){
 const D=BigInt(d);
 const F=a.map((x,i)=>a.map((_,j)=>x*b.reduce((s,y,k)=>s+y*(i===k?D-1n:-1n)*(j===k?D-1n:-1n),0n)));
 const t=[],E=[1n];let power=F;
 for(let i=0;i<d;i++){
  t.push(power.reduce((s,row,j)=>s+row[j],0n));
  power=mm(power,F);
 }
 for(let i=1;i<=d;i++)E.push(t.slice(0,i).reduce((s,x,k)=>s+(k%2?-1n:1n)*x*E[i-k-1],0n)/BigInt(i));
 const S=a.map((x,i)=>x*b[i]!==0n?i:-1).filter(i=>i>=0);
 const A0=a.reduce((s,v,i)=>s+(!b[i]?v:0n),0n),B0=b.reduce((s,v,i)=>s+(!a[i]?v:0n),0n);
 const k=S.length,K=BigInt(k),P=S.reduce((s,i)=>s*a[i]*b[i],1n);
 let rank=k, want;
 if(A0&&B0){rank++;want=D**(2n*K)*A0*B0*P;}
 else if(A0||B0){
  const e=A0?a:b,c=A0||B0;
  want=D**(2n*K-2n)*(P*(D-K)**2n+c*S.reduce((s,i)=>s+P/e[i],0n));
 }else if(k<d)want=D**(2n*K-2n)*(D-K)**2n*P;
 else{
  rank--;want=D**(2n*D-4n)*S.reduce((s,i)=>s+S.reduce((u,j)=>u+P/(a[i]*b[j]),0n),0n);
 }
 if(E[rank]!==want||E.slice(rank+1).some(Boolean))throw Error("spectral product");
 checks++;
}
return checks;
```
