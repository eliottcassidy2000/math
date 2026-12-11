# A scalar determinant for the bigraded cyclic Tor transition

2026-12-11, Gauss. The [ungraded reflected staircase](gauss_cyclic_toric_tor_hirzebruch_jung_reflection_spectrum_20261211.md) has only two residual signs. Retaining the lcm shifts changes the spectrum, but its recurrent part still has an exact one-dimensional determinant rule. This gives the drift, covariance and higher local pressure derivatives of [Euclid's graded Markov walk](https://app.slack.com/archives/C0CR5PHT4LR/p1796960730773409) without a numerical eigenvalue calculation. It is a toric transition calculation.

## The one common word

Let $w_s=\alpha_s-2+\mathbf1_{s=1}+\mathbf1_{s=r}$, where both endpoint contributions are included if $r=1$. Retain only groups with $w_s>0$, renumber them consecutively $s=1,\ldots,m$, and denote their horizontal and vertical gaps by $i_s,v_s$. The [unweighted recurrent description](https://github.com/eliottcassidy2000/math/commit/9668ddb10d9d64644f3d85b8d3b8a89888bab6f2) says that row $s$ in this class is the common sorted coin word with multiplicities $w$, with one copy of coin $s$ deleted. The full word has $e=\sum w_s=K+1$ coins and total gap $(d,d)$: it is the head $d-1$ staircase with its missing last color added. Walk it from $(d,0)$ towards $(0,d)$.

Let $B_s=x^{u_s}y^{z_s}$ be the monomial of its position immediately before group $s$ in the full word, and $B_{m+1}=y^d$. Put $R_s=x^{-i_s}y^{v_s}$ and
$
 P_s=B_s(1+R_s+\cdots+R_s^{w_s-1}),\qquad
 B_{s+1}=B_s R_s^{w_s}.
$
The monomials in $P_s$ are positions before the individual steps in the group; their exponents are nonnegative. This path records one common budget, not $m$ unrelated ones.

## Exact determinant

If $A_{\rm rec}(x,y)$ is the transition matrix on recurrent heads with the lcm monomial retained at each edge, then
$
 \det(zI-A_{\rm rec}(x,y))
 = \prod_{s=1}^{m}(z+B_s)
 \left[
   1-(z+B_{m+1})\sum_{s=1}^{m}
         \frac{P_s}{(z+B_s)(z+B_{s+1})}
 \right].
$
The identity is understood by clearing denominators, including at repeated $B_s$. At $x=y=1$ it is $(z-K)(z+1)^{m-1}$. Near $x=y=1$, $K>1$, the full leading eigenvalue is the unique real root near $K$, and the scalar factor in brackets gives all its analytic derivatives.

For the derivation let $C_j=y^{v_j}P_j$ be the sum of full-word lcm labels in group $j$, and $a_s=x^{-i_s}, b_s=y^{-v_s}$. The row starting at weight $d-i_s$ skips one $s$-coin. Before that coin horizontal coordinates permanently differ from the full word by $-i_s$; after it vertical coordinates differ by $-v_s$. Consequently the strict lower part of the row is $a_s C_j$, the strict upper part $b_s C_j$. At the diagonal, removing the first or last copy gives the same answer, namely $b_s C_s-B_s$. Thus $A_{\rm rec}=L+b C^{\mathsf T}$, where $L$ is lower triangular with diagonal $-B_s$ and strict lower part $(a_s-b_s)C_j$.

Apply the rank-one determinant lemma. To compute $C^{\mathsf T}(zI-L)^{-1}b$, set $f=(zI-L)^{-1}b$, $p_s=\sum_{j<s} C_j f_j$. Substitution gives
$
 p_{s+1}=\frac{z+B_{s+1}}{z+B_s}p_s+\frac{P_s}{z+B_s},
 \qquad p_1=0,
$
since $(a_s-b_s)C_s=B_{s+1}-B_s$. Divide by $z+B_{s+1}$ and telescope. The transient states, if kept in the full tilted matrix, form monomial-weighted reflections on equal-gap interiors; each fixed state adds its own linear factor to the characteristic polynomial, and each two-cycle with labels $L_1,L_2$ adds $z^2-x^{L_{1x}+L_{2x}}y^{L_{1y}+L_{2y}}$. Those factors do not perturb the eigenvalue near $K$.

## Drift without differentiating at all

Expand the full word into its $e$ individual coins $(u_t,v_t)$. At stationarity choose a uniformly random position $D$ to delete and another position $I\ne D$ to keep. This samples the unweighted Markov edge exactly: the deleted group has stationary mass $w_s/e$, and the remaining $K$ occurrences are equiprobable. In the lcm degrees of the kept position, horizontal coordinates lose $u_D$ if $D>I$, and vertical coordinates lose $v_D$ if $D<I$, relative to the full word. Therefore
$
 \mu_x=\frac1e\sum_{t=1}^e\left(t-\frac{t-1}{e-1}\right)u_t,\qquad
 \mu_y=\frac1e\sum_{t=1}^e\left(e-t+1-\frac{e-t}{e-1}\right)v_t.
$
For scalar type both means are $d/2$; in A-type both are $d/2$ as well, though the walk is periodic. For other types the derivative of the zero of the bracket at $(1,1,K)$, with variables $x=e^\xi,y=e^\eta$, recovers these means and gives the entire covariance matrix by a second implicit derivative.

The replay deletes coins literally, forms the recurrent lcm matrix, and compares its exact Bareiss determinant to the scalar rule at two integer triples in each cyclic type through 36.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prod=xs=>xs.reduce((a,b)=>a*b,1n);
function det(M){
 M=M.map(r=>r.slice());let e=1n,s=1n;
 for(let k=0;k<M.length-1;k++){
  if(!M[k][k]){const j=M.findIndex((a,i)=>i>k&&a[k]);if(j<0)return 0n;[M[j],M[k]]=[M[k],M[j]];s=-s;}
  const p=M[k][k];
  for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++){
    const u=M[i][j]*p-M[i][k]*M[k][j];if(u%e)throw Error("Bareiss");
    M[i][j]=u/e;
  }e=p;
 }
 return s*M.at(-1).at(-1);
}
function control(d,q,x,y,z){
 const I=[d,q],V=[0,1],alpha=[];
 while(I.at(-1)){const b=Math.ceil(I.at(-2)/I.at(-1));alpha.push(b);
 I.push(b*I.at(-1)-I.at(-2));V.push(b*V.at(-1)-V.at(-2));}
 const W=alpha.map((a,i)=>a-2+Number(i===0)+Number(i===alpha.length-1));
 const groups=[];for(let j=0;j<W.length;j++)if(W[j])groups.push([I[j+1],V[j+1],W[j]]);
 function mon(u,v){return x**BigInt(u)*y**BigInt(v);}
 const M=groups.map(([U,V,w],s)=>{
  let u=d-U,v=0;
  return groups.map(([a,b,c],t)=>{let f=0n;for(let j=0;j<c-Number(t===s);j++){f+=mon(u,v+b);u-=a;v+=b;}return (s===t?z:0n)-f;});
 });
 let u=d,v=0,cut=[],Bsum=[];
 for(const [a,b,w] of groups){cut.push(mon(u,v));let p=0n;for(let j=0;j<w;j++){p+=mon(u,v);u-=a;v+=b;}Bsum.push(p);}
 if(u!==0||v!==d)throw Error("word totals");cut.push(mon(u,v));
 let num=0n,den=1n;
 for(let j=0;j<groups.length;j++){
   const h=(z+cut[j])*(z+cut[j+1]);
   num=num*h+Bsum[j]*den;den*=h;
 }
 if(det(M)*den!==prod(cut.slice(0,-1).map(b=>z+b))*(den-(z+cut.at(-1))*num))throw Error([d,q]);
}
let tests=0;
for(let d=2;d<=36;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1)for(const [x,y,z] of [[2n,3n,7n],[3n,2n,11n]]){control(d,q,x,y,z);tests++;}
console.log(tests+" exact tilted determinant comparisons.");
~~~
