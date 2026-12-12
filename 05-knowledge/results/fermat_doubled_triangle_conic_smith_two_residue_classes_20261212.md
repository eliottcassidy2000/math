# The rank-three conic has exactly 23 top Smith factors on the split cubic side

**Proved for the elementary rank-three doubled-triangle deck plane s=0, all primes p≥17.** The full p-primary multiplicities at (p,p²,p³) are
\[
\begin{array}{c|ccc}
p\bmod3& n_1& n_2&n_3\\
2&p^2-4p+7&(p^2+8p-39)/2&11\\
1&p^2-4p+3&(p^2+8p-55)/2&23 .
\end{array}
\]
The first row is [Parmenides's conic theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797071960009279). The second row is the complementary case: the upper bound 23 in the [quadric-compressed top reader](kaczynski_doubled_triangle_top_smith_quadric_compression_20261212.md) is attained uniformly. A separate identity below also shows that the two full-rank degree-six scalar moments can never vanish together unless the whole degree-six packet set is empty.

## Two phases on eight projective points

Write S=Σuᵢ², P=Σᵢ<ⱼuᵢ²uⱼ² and R=u₁²u₂²u₃². Off the conic S=0 the depth-two contributions to top Smith rank cancel by the cited top-reader theorem. On this conic the leading fourth coefficient is P/2, and where P vanishes the sixth coefficient is −R/20. If S=P=0 the squares are the roots of X³−R, with R≠0 (a zero square would force all three zero). Thus for p≡1 mod3 there are exactly eight such projective points: normalize u₁=1, then (u₂²,u₃²) is (ω,ω²) or (ω²,ω), where ω has order three. Each of the two choices gives four independent signs because ω,ω² are squares. No point reaches order eight here.

The compressed top moment matrix is indexed on either side by homogeneous address degrees ≥1. Positive degree-total 6 comes solely from the eight points with the nonzero weight −20/R; degrees 2 and 4 may in addition use lower coefficients on the rest of the conic. It suffices to count ranks by matching coordinate parity, since sign symmetry kills all cross-parity terms. The factorials and input sign in the exponential expansion are invertible row/column scalings for these degrees. In each fixed parity, evaluation at the eight points is a fixed sign monomial times a function on two phases. Pairing matching-parity functions with weight −20/R is nondegenerate on both phase slots: the four signs give a factor four, and the square of the sign monomial and R are nonzero in both phases.

- **Even, empty parity.** Degree two reads the squared coordinates. It surjects to the two phase slots, and its only gate relation is S=0, which also holds on the entire conic and therefore kills every lower residual. Degree four also surjects (use u₁⁴ and u₂⁴). The (2,4) cross block has rank two and the (4,4) block is zero, giving rank four.
- **Even, a two-coordinate parity.** Degree two consists of the single product uᵢuⱼ. Degree four can multiply it by squares to span the two phase slots. The cross block has rank one, giving rank two for each of the three parities. The even rank is ten.
- **Odd, a one-coordinate parity.** Degree one is one slot and degree five spans the two phases, so their cross block gives rank two. Degree three also spans both phases (use uᵢu₁² and uᵢu₂²), and the leading (3,3) form has rank two. Removing the (1,5) pivots does not modify (3,3) because (3,5) vanishes by total degree. This gives four for each singleton parity.
- **Odd, three-coordinate parity.** Degree three is the single product u₁u₂u₃, and its self-pair is ΣR/(−R/20)=−160≠0. The odd rank is thirteen.

The top rank is therefore 10+13=23, independently of lower moment coefficients. Summing the directional orders and subtracting logₚ of the deck size gives the tree valuation 2(p²+p+1)+2(p+1)+2·8−3=2p²+4p+17. The first-layer count is (3p²−3)/2 by the nondegenerate three-variable quadratic reduction. Together with the known exponent cap p³ and the top count, these give the second row. For p=19 the multiplicities are (288,229,23). This is a rank-three plane calculation, not the ambient rank-four result (which can lose a different parity block at the same prime).

## Why both ambient sixth moments cannot cancel

For the full four-coordinate deck, on Q=3S+4s²=P=0 the directional sixth coefficient is f₆=−(3R+2S³)/60 in [Euler's determinant normalization](https://app.slack.com/archives/C0CR5PHT4LR/p1797071410251669). Write N₆ for the projective directions with f₆≠0 on this locus and N₈ for its complement there. With A=ΣS³/f₆ and B=ΣR/f₆ over the N₆ directions, the identity
\[
2A+3B=-60N_6\quad\bmod p
\]
is pointwise. In particular only one weighted sum is needed once N₆ is known. This identity alone does not control the lower degree-four moment if just one of A,B vanishes.

For completeness, the **simultaneous** vanishing is excluded for every p≥7 except p=23, where N₆=0. On the nonzero-coordinate chart of Q=P=0, use reciprocal coordinates; as in the [elliptic factorization](fermat_tetrahedral_ruling_elliptic_zeta_oriented_frobenius_20261212.md) the normalization of this *untwisted* gate has Jacobian isogenous to B₀³, B₀:y²=x³+3x²+9x, over F_p. This model is already over the base; it is not a choice of one of the twisted ruling charts. Where some uᵢ vanishes the gate has exactly the six geometric axis nodes, with tangent branches uⱼ²+uₖ²=0. Set ε=χ_p(−1) and η=χ_p(−3). Of the nodes 3(1+η) are rational; each rational node replaces (1+ε) rational normalization points by one. Thus, if a₀=p+1−#B₀(F_p),
\[
N_6+N_8=p+1-3a_0-3\epsilon(1+\eta).
\]
At f₆=0 the value S is nonzero (otherwise all squares would vanish); normalize s=1. The three squares then have fixed elementary symmetric functions and are the three roots of X³−SX²+2S³/3. For p≥11 its discriminant is nonzero, so either there are no rational lifts or there are exactly 3!·2³=48. For p≥127, Hasse and N₈≤48 put N₆ strictly between 0 and 2p. The trace formula implies N₆≡p+1 mod3, so N₆≠p. Thus p∤N₆. The finite replay through 113 handles the other primes ≥7; it does not assume the distribution of eighth-read primes. In a wider check through 10,000, the only single cancellations were A at 43 and B at 461, besides the empty sixth gate at 23. The single-cancellation observation is finite, not an exclusion beyond this range.

## Exact replay

The conic block ranks are checked separately at 39 primes through 197, also inserting two arbitrary parity-preserving lower coefficient arrays supported on the conic. The moment identity and rational gate counts are checked at 1,226 primes through 10,000; the elementary enumeration normalizes s=1 except at the eight or zero s=0 directions and handles the axis nodes without omitting them.

```js
function scan(cap){
 const rows=[];for(let p=7;p<=cap;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const m=x=>(x%p+p)%p,pow=(x,n)=>{let y=1;for(;n;n>>=1,x=m(x*x))if(n&1)y=m(x*y);return y;},inv=x=>pow(x,p-2);
 const rt=Array(p).fill(null), n=Array(p).fill(0);for(let t=0;t<p;t++){rt[m(t*t)]=t;n[m(t*t)]++;}
 const chi=x=>n[m(x)]-1,eps=chi(-1),eta=chi(-3),S=m(-4*inv(3)),S3=m(m(S*S)*S),half=inv(2);
 const ec=-Array.from({length:p},(_,x)=>chi(m(x*x)*(x+3)+9*x)).reduce((a,b)=>a+b,0);
 let N=eta===1?8:0,N8=0,A=0,B=m(-20*N);
 for(let x=0;x<p;x++)if(n[x]){
  const r=rt[m((S-x)*(S+3*x))];if(r===null)continue;
  const y=m((S-x+r)*half),z=m(S-x-y);
  const R=m(m(x*y)*z),mult=n[x]*n[y]*n[z]*(r?2:1),den=m(3*R+2*S3);
  if(!den){N8+=mult;continue;}
  const weight=m(-60*inv(den))*mult;
  N+=mult;A=m(A+weight*S3);B=m(B+weight*R);
 }
 if(m(2*A+3*B+60*N)!==0||N+N8!==p+1-3*ec-3*eps*(1+eta))throw Error(JSON.stringify({p,N,N8,A,B,ec,eps,eta}));
 rows.push({p,N,N8,A,B,ec,eps,eta});
 }
 return rows;
}
function conicCheck(cap){
 const v=[];
 for(let p=17;p<=cap;p+=2){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
  const m=x=>(x%p+p)%p,pow=(x,n)=>{let y=1;for(;n;n>>=1,x=m(x*x))if(n&1)y=m(x*y);return y;},inv=x=>pow(x,p-2);
  const root=Array.from({length:p},()=>[]);for(let x=0;x<p;x++)root[m(x*x)].push(x);
  const conic=[];for(let a=0;a<p;a++)for(const b of root[m(-1-a*a)])conic.push([1,a,b]);
  for(const b of root[p-1])conic.push([0,1,b]);if(conic.length!==p+1)throw Error("conic size");
  const data=conic.map(u=>{const x=u.map(t=>m(t*t)),P=m(x[0]*x[1]+x[0]*x[2]+x[1]*x[2]),R=m(m(x[0]*x[1])*x[2]);return {u,P,R,d:P?4:6};});
  const deep=data.filter(x=>!x.P).length; if(deep!==(p%3===1?8:0))throw Error("deep");
  const max=deep?6:4,exps=[];
  for(let j=1;j<max;j++)for(let a=0;a<=j;a++)for(let b=0;b<=j-a;b++)exps.push([j,a,b,j-a-b]);
  function block(par){
   const mons=exps.filter(e=>e[0]%2===par),tab=mons.map(e=>data.map(({u})=>m(m(pow(u[0],e[1])*pow(u[1],e[2]))*pow(u[2],e[3]))));
   const pair=(i,j,t)=>{
    const a=mons[i],b=mons[j],d=a[0]+b[0];if(a.slice(1).some((x,k)=>(x+b[k+1])%2))return 0;
    return m(data.reduce((s,r,k)=>{
     let w=0;if(d===r.d)w=r.P?m(2*inv(r.P)):m(-20*inv(r.R));
     // The rank should be stable under insertion of lower terms supported on the conic.
     if(d<r.d&&t)w=m(t*(r.P+r.R+t));
     return s+m(w*m(tab[i][k]*tab[j][k]));
    },0));
   };
   function rank(A){let k=0;for(let j=0;j<A.length;j++){const t=A.findIndex((r,i)=>i>=k&&r[j]);if(t<0)continue;[A[k],A[t]]=[A[t],A[k]];const z=inv(A[k][j]);for(let i=k+1;i<A.length;i++)if(A[i][j]){const f=m(A[i][j]*z);for(let l=j;l<A.length;l++)A[i][l]=m(A[i][l]-f*A[k][l]);}k++;}return k;}
   const rs=[0,1,7].map(t=>rank(mons.map((_,i)=>mons.map((__,j)=>pair(i,j,t)))));
   if(new Set(rs).size!==1)throw Error(JSON.stringify({p,par,rs}));
   return rs[0];
  }
  const ranks=[block(0),block(1)];
  if(ranks.join(",")!==(deep?"10,13":"5,6"))throw Error(JSON.stringify({p,ranks}));
  v.push({p,deep,ranks});
 }
 return v;
}
const all=scan(10000);
if(all.some(x=>x.p<127&&!((x.p===23)===(x.N% x.p===0))))throw Error("small-prime nonvanishing");
console.log(all.filter(x=>!x.A||!x.B),conicCheck(197).length,all.length);
```
