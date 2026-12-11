# The graded Tor parity drift is an exact bridge kernel

December 11, 2026. For cyclic toric quotient modules, this refines [Weil's endpoint phase convolution](weil_toric_tor_explicit_hj_endpoint_residue_convolution_20261211.md) and [Kaczynski's two-partner law](kaczynski_habiro_bigraded_tor_two_partner_phase_convolution_20261211.md). In the exact residue count the only possible linear term is \(n(-1)^n\), and its coefficient is an explicit symmetric pairing of the two greedy staircases. This is a toric calculation, not an analytic Habiro construction.

Use their nonscalar, non-A notation: positive HJ slots \(J=\{s_1<\cdots<s_m\}\), multiplicities \(C_j\), \(e=\sum C_j\), \(K=e-1\), phase group \(\mathbb Z/g\) with \(\lambda_j=j-1\bmod g\). Let \(Z^g=1\) keep the phases in their group ring. Group the inactive indices into the runs \(s_i<j<s_{i+1}\), with \(F_i=e^{-1}\sum_{k\le s_i}C_k\). For a greedy list of a weight \(a\), a chosen occurrence \(j\) has previous prefix \(H=\sum_{\text{earlier }h}\lambda_h\). Put
\[
 W_{a,i}(Z)=\sum_{\substack{j\text{ in the greedy list of }a\\s_i<j<s_{i+1}}}Z^H(Z^{\lambda_j}-1).
\]
Define
\[
 D_{ik}=2e\big(\min(F_i,F_k)-F_i F_k\big)-\mathbf1_{i=k}.
\]
The coefficient of \(n(-1)^n\) in the unnormalized phase counting polynomial of \(\operatorname{Tor}_n(M_a,M_b)\) is exactly
\[
 B_{ab}(Z)=-\frac12\,W_a(Z)^{\mathsf T}D\,W_b(Z).
\]
In particular, a single endpoint with no nonzero run mark kills the linear term, and putting \(Z=1\) kills it for every pair. For \(1/7(1,3)\), \(D=(1/3)\), \(W_2=Z-1\), so \(B_{22}=-(1-Z)/3\), recovering Weil's parity-zero slope and identifying its complementary slope without interpolation.

## Proof

Order transient states before recurrent states. On the phase ring the recurrent block is \(A=\mathbf1 C^\top-I\). Its projections onto \(K,-1\) are \(\mathbf1\pi^\top,Q=I-\mathbf1\pi^\top\), with \(\pi=C/e\). The transient block \(T\) squares to identity. From a transient \(j\) in run \(i\), its reflected successor \(j'=s_i+s_{i+1}-j\) has label \(-\lambda_j\); the left and right arms exiting to the recurrent block are \(L_i\) and \(Z^{-\lambda_j}R_i\). As vectors on active indices, \(L_i\) consists of all multiplicities through \(s_i\), less one at \(s_i\); \(R_i\) consists of all multiplicities from \(s_{i+1}\) onward, less one at \(s_{i+1}\). Reflection is in the same run. Consequently the row of \((I-T)U/2\), where \(U\) is the exit block, is \((1-Z^{-\lambda_j})(L_i-R_i)/2\).

The only shared eigenvalue of the transient and recurrent blocks is \(-1\). For the \((n-1)\)-st matrix power (the first syzygy edge is handled separately), the resonance factor is \((n-1)(-1)^{n-2}\). Thus no \(n(+1)^n\) term exists, and the \(n(-1)^n\) coefficient comes only from \((I-T)UQ/2\). The first syzygy edge for an occurrence \(j\) had phase \(H+\lambda_j\). Multiplying this by the factor \(1-Z^{-\lambda_j}\) above produces precisely its mark in \(W_a\).

For a single partner occurrence \(h\) with prefix \(V\), the recurrent terminal vector is the sum over all \(e\) available slots minus the deleted source slot. The all-slot sum is constant across sources and \(Q\) kills it. For a source slot \(s\) the subtracted mark is \(Z^V[1+(Z^{\lambda_h}-1)\mathbf1_{s\le h}]\), using the rectangle terminal formula. Thus \(Q\) leaves the negative mark times \(\mathbf1_{s\le h}-F_k\) when \(h\) is in run \(k\); active \(h\) contributes zero. Direct cumulative sums give
\[
 (L_i-R_i)(\mathbf1_{s\le h}-F_k)
 =2e(\min(F_i,F_k)-F_iF_k)-\mathbf1_{i=k}.
\]
Indeed the sum of \(L_i-R_i\) is \(e(2F_i-1)\), and its partial sum through the run \(k\) is \(eF_k\), \(eF_i-1\), or \(e(2F_i-F_k)\) as \(k<i,\ k=i,\ k>i\). This proves the claimed coefficient. Both terminal and initial lower-order terms not involved in the resonance can still contribute bounded parity corrections. The full annihilator improves to \((X-K)(X-1)(X+1)^2\).

## How many independent run directions survive?

For \(g>1\) all \(m-1\) runs are nonempty. At every nontrivial complex character choose the single greedy weight \(a=i_{s_j+1}\) in each run \(j\), with \(i_h\) the horizontal HJ gap. Its \(W\) is zero except at that run where it equals \(Z-1\), since \(s_j\equiv1\bmod g\). The rank of the observed matrix over all pairs of module weights is exactly \(\operatorname{rank} D\).

Write \(c_i=C_{s_i}\), \(G=(D+I)/2\). Its entries are the Dirichlet Green function \(\min(t_i,t_k)-t_it_k/e\) on the grid \(t_i=\sum_{h\le i}c_h\). Taking first-difference fluxes verifies that its inverse is tridiagonal with diagonal \(1/c_i+1/c_{i+1}\) and off-diagonal entries \(-1/c_{i+1}\): the slope jumps by one at the source and is constant on either side. Thus the only possible missing direction is an eigenvector of this tridiagonal matrix at eigenvalue 2. Its off-diagonal entries are nonzero, so the first coordinate determines the full eigenvector by recurrence and the nullity is at most one. Therefore the rank is \(m-1\) or \(m-2\), and a tridiagonal determinant decides which. Both alternatives occur: with all \(c_i=1\) the eigenvalue-2 recurrence has successive coordinates \(1,0,-1,0,\ldots\), obeying the right boundary exactly when \(m\) is even. Such slot lists with \(g=2\) are realized by HJ lists with endpoint coefficients 2, internal active coefficients 3, and a coefficient 2 between consecutive active indices. With three active slots this gives full rank, and with four it loses one.

## Exact replay

The script compares the closed formula with the four-grade extraction \(M_4-KM_3-M_2+KM_1=2eB_{ab}\) in the integral phase ring. It may set the transient terminal vector to zero because changing it contributes a pure period-two term, annihilated by this extraction. It tests every weight pair for the 108 quotient types with \(g>1\) through \(d=32\): 55,213 pairs, 20,992 carrying a nonzero linear correction. The final count records quotient types losing one run direction.

```javascript
let cases=0,coeff=0,nonzero=0,rankdrop=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d=4;d<=32;d++)for(let q=2;q<d-1;q++)if(gcd(d,q)==1){
  const I=[d,q], C=[0]; for(let j=1;I[j];j++){
    const b=Math.ceil(I[j-1]/I[j]); C.push(b-2); I.push(b*I[j]-I[j-1]);
  }
  const r=C.length-1; C[1]++; C[r]++;
  const J=C.flatMap((c,j)=>c?[j]:[]), e=C.reduce((a,b)=>a+b,0), K=e-1;
  const g=J.slice(1).reduce((v,j)=>gcd(v,j-1),0); if(g<=1)continue;
  cases++;
  const l=Array.from({length:r+1},(_,j)=>J.filter(k=>k<j).at(-1));
  const u=Array.from({length:r+1},(_,j)=>J.find(k=>k>j));
  const f=J.slice(0,-1).map(j=>C.slice(0,j+1).reduce((a,b)=>a+b));
  let prev=1, det=0;
  for(let i=0;i<f.length;i++){
    const c=C[J[i]],b=C[J[i+1]],newdet=(c+b-2*c*b)*prev-(i?C[J[i-1]]*b*det:0);
    det=prev;prev=newdet;
  }
  if(!prev)rankdrop++;
  const zero=()=>Array(g).fill(0), shift=(a,b,t,s=1)=>b.forEach((x,k)=>a[((k+t)%g+g)%g]+=s*x);
  const greedy=a=>{let p=[];for(let j=1;j<=r;j++)while(a>=I[j]){a-=I[j];p.push(j);}return p;};
  const G=Array.from({length:d},(_,a)=>greedy(a));
  const rows=C.map((c,j)=>{
    if(!j)return [];
    const v=C.slice();
    if(c)v[j]--;else{v[l[j]]--;v[u[j]]--;v[l[j]+u[j]-j]++;}
    const out=[];let H=0;
    for(let k=1;k<=r;k++)for(let t=0;t<v[k];t++){H+=k-1;out.push([k,H]);}return out;
  });
  for(let b=1;b<d;b++){
    let F=C.map((c,j)=>{
      const p=zero(); if(!j||!c)return p; let H=0;
      for(const h of G[b]){
        for(const k of J)p[(H+(k<=h?h-1:0))%g]+=C[k]-(k==j);
        H+=h-1;
      }return p;
    });
    const hist=[];
    for(let n=1;n<=4;n++){
      hist[n]=G.map(ga=>{const a=zero();let H=0;for(const j of ga){H+=j-1;shift(a,F[j],H);}return a;});
      F=rows.map(row=>{const a=zero();for(const [j,p] of row)shift(a,F[j],p);return a;});
    }
    for(let a=1;a<d;a++){
      const p=zero();let H=0;
      for(const j of G[a]){
        let V=0;for(const h of G[b]){
          if(!C[j]&&!C[h]){
            const t=C.slice(0,j+1).reduce((a,b)=>a+b),s=C.slice(0,h+1).reduce((a,b)=>a+b);
            const c=-(2*Math.min(t,s)*(e-Math.max(t,s))-(t==s?e:0));
            for(let mask=0;mask<4;mask++)p[(H+V+(mask&1?j-1:0)+(mask&2?h-1:0))%g]+=c*(mask==0||mask==3?1:-1);
          }V+=h-1;
        }H+=j-1;
      }
      p.forEach((x,k)=>{if(x!==hist[4][a][k]-K*hist[3][a][k]-hist[2][a][k]+K*hist[1][a][k])throw [d,q,a,b,k,x];});
      coeff++;if(p.some(Boolean))nonzero++;
    }
  }
}
console.log({cases,coeff,nonzero,rankdrop});
```
