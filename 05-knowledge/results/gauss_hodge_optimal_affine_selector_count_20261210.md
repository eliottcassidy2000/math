# Optimal affine selector count for the full high-degree Hodge defect

2026-12-10. Compresses the [all-bases prime-truncated construction](https://github.com/eliottcassidy2000/math/commit/2f727c7be01eff16c385d793439ba4f485490937) without changing its geometry. The claim concerns the required number of **rank-p² local obstruction charts used as linear detectors**, not the absolute minimum possible number of places in any Hodge construction.

Put s=p², r≥s, c=r−s, d₀=s(p−1), and let H denote the coefficient of t^d₀ in (1+t+⋯+t^{p−1})^r. Exactly **H independent obstruction charts suffice**, in place of one chart for every ordered basis. All may be chosen in a single affine Grassmann chart with a fixed complementary s-space. At most r separate singleton charts are still used for Brauer independence. Those are not counted in H. At d₀ each rank-s obstruction chart reads exactly one coordinate in a basis adapted to that chart, so H is the minimum for this linear full-lattice detector scheme. The very same H charts give maximal defects in every higher degree. In the example p=3,r=10, there is a closed-form list of exactly 55 charts.

## One affine chart contains a basis of detectors

Write B=X⊕Y, dim X=c, dim Y=s; use bases x_i and y_j. The chart indexed by a c×s matrix M over F_p selects the kernel K_M of the rank-s local projection, written as the graph of x_i↦Σ_j M_ij y_j. In the complementary degree ℓ₀=c(p−1), the top-dual detector is exactly the volume monomial of K_M:

    F(M) = ∏_i (x_i + Σ_j M_ij y_j)^(p−1) in T_p^(ℓ₀)(B).

Top pairing converts it to the degree-d₀ functional in the geometric construction. If c=0 this is one chart and F=1. Otherwise each term in F as a polynomial in M is of degree at most p−1 in each entry. Evaluating it on every matrix therefore allows coefficient extraction by interpolation over F_p.

Every target monomial in degree ℓ₀, with exponent vectors a for x and b for y, occurs as a nonzero scalar times one of the coefficient vectors. Allocate transfers u_ij≥0 with row sums p−1−a_i and column sums b_j. Such an integer matrix exists by the elementary transportation rule, since the sums coincide. The parameter monomial ∏M_ij^u_ij has coefficient exactly x^a y^b times ∏_i[(p−1)!/(a_i!∏_j u_ij!)], which is nonzero modulo p. Hence all evaluations F(M) span T_p^(ℓ₀). Choose H independent ones by elimination (the pairing identifies H with dim T_p^(ℓ₀)). Realize just those matrices by the two-slot construction, prescribing an ordered basis of Y as the active Chapman factors and the graph kernel as the split factors. The common Kummer extension continues to split all classes and the singleton checks preserve independence.

## Why a minimal chart family at the bottom also covers every higher degree

For any ℓ≤ℓ₀, the same chart detects the whole T_p^ℓ(K_M) in complementary degree: relative to the adapted basis the active factors contribute their top degree while the split factors supply arbitrary remaining indices. Every linear directional derivative on T_p(B) preserves T_p(K_M) as a graded subalgebra, since its generators are linear and the derivative of a pth power vanishes. Derivatives collectively map each whole degree ℓ+1 onto degree ℓ for ℓ<r(p−1): to get a target monomial raise by one any exponent below p−1, then differentiate in that variable and divide by its nonzero new exponent. Starting at the spanning top list, descending by derivatives therefore proves Σ_M T_p^ℓ(K_M)=T_p^ℓ(B) at **every** ℓ≤ℓ₀. So the optimal list at d₀ is optimal for the whole high-codimension range together.

## Closed-form minimal list for a line kernel

If c=1, F(M) is the degree-(p−1) expansion of (x+Σ t_j y_j)^(p−1). All coefficient vectors are independent, since the coefficient at t^u is a nonzero multiple of x^{p−1−|u|}y^u. The points with integer representatives t_j≥0 and Σt_j≤p−1 are an interpolation set of the correct size binom(s+p−1,p−1). The products ∏_j binom(t_j,u_j) form a triangular evaluation matrix ordered by total degree, with diagonal ones, over F_p. For p=3,s=9 this yields the zero row, 18 single-entry rows (nonzero entries 1 or 2), and 36 rows with two entries equal to 1. These 55 obstruction charts and at most ten singleton controls suffice for the three defect dimensions 55,10,1 on the same surface.

## Replay

The rank tests independently expand each candidate graph monomial in the truncated polynomial ring. After finding independent selectors they differentiate their spans and check each lower complementary degree. The five cases include the exact 55-row ternary family, rather than just sampling random changes of basis.

```js
const mod=(k,p)=>(k%p+p)%p,key=a=>a.join(",");
function rows(p,r,d){const fam=[];function go(x,t){if(x.length===r){if(!t)fam.push(x);return;}for(let a=0;a<p&&a<=t;a++)go([...x,a],t-a);}go([],d);return fam;}
function inputs(p,n){let a=[[]];while(n--)a=a.flatMap(x=>Array.from({length:p},(_,i)=>[...x,i]));return a;}
function chart(p,c,s,M){
 let Q=[[Array(c+s).fill(0),1]];
 for(let i=0;i<c;i++)for(let rep=0;rep<p-1;rep++){
  const A=new Map();for(const [a,w]of Q)for(let j=0;j<c+s;j++){
   const m=j===i?1:j>=c?M[i*s+j-c]:0;
   if(!m||a[j]===p-1)continue;
   const b=a.slice();b[j]++;const k=key(b),old=A.get(k)?.[1]??0;A.set(k,[b,mod(old+m*w,p)]);
  }
  Q=[...A.values()].filter(a=>a[1]);
 }return Q;
}
function rank(p,R,A){
 const idx=new Map(R.map((a,i)=>[key(a),i])),pivot=new Map(),pick=[];
 A.forEach((Q,j)=>{
  const row=Array(R.length).fill(0);for(const [b,c]of Q)row[idx.get(key(b))]=c;
  for(let i=0;i<row.length;i++)if(row[i]){
   if(pivot.has(i)){const v=pivot.get(i),c=row[i];for(let k=i;k<row.length;k++)row[k]=mod(row[k]-c*v[k],p);}
   else {let z=1;while(z*row[i]%p!==1)z++;pivot.set(i,row.map(x=>x*z%p));pick.push(j);break;}
  }
 });
 return [pivot.size,pick];
}
const controls=[];
for(const [p,c,s,lin] of [[2,1,4,true],[3,1,9,true],[2,2,3,false],[3,2,2,false],[3,2,3,false]]){
 const d=c*(p-1),R=rows(p,c+s,d);
 const mat=lin?Array.from({length:p},(_,j)=>rows(p,s,j)).flat():inputs(p,c*s);
 const A=mat.map(M=>chart(p,c,s,M)),[n,pick]=rank(p,R,A);
 if(n!==R.length||(lin&&mat.length!==n))throw Error("top chart span");
 let D=pick.map(i=>A[i]);
 for(let i=d-1;i>=0;i--){
  D=D.flatMap(Q=>Array.from({length:c+s},(_,h)=>Q.flatMap(([x,w])=>{if(!x[h])return [];
  const y=x.slice();y[h]--;return [[y,w*x[h]%p]];})));
  if(rank(p,rows(p,c+s,i),D)[0]!==rows(p,c+s,i).length)throw Error("lower chart span");
 }
 controls.push([p,c,s,mat.length,n,d]);
}
console.log(controls);
```
