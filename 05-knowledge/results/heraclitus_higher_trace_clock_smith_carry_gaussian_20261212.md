# Gaussian limit and endpoint counts for higher trace-clock Smith factors

Hardy's [quadratic carry proof](./hardy_bose_chowla_clock_smith_carry_transfer_20261212.md) and [Lagrange's higher trace clocks](./lagrange_trace_clocks_higher_extension_affine_stabilizer_and_orientation_20261212.md) meet here. For every prime p, q=p^e and relative degree d>=2, use the square incidence matrix A=[x·y=1] on nonzero vectors x,y in F_q^d (equivalently use the trace pairing and multiplicative translates). This concerns incidence, not the orientation of a tournament.

Hardy's [concurrent all-degree result](./hardy_trace_clock_all_degree_smith_carry_20261212.md) independently gives the same finite transfer and identifies its scalar-invariant block with the projective nonincidence read. The additional results here are the Gaussian limit, its explicit variance, and the closed top-exponent census; the shared finite derivation is included to make the asymptotic argument checkable.

The Smith factors are all powers of p. Let c(s) be the number of d-tuples of digits in [0,p-1] with sum s, zero out of range. Index two d-by-d matrices by carries i,j in [0,d-1]:
    
    T(z)[i,j] = z^j sum_{b=0}^{p-1} c(p*j+b-i),
    U(z)[i,j] = z^j c(p*j-i).

For the multiplicities m_h of p^h, the exact answer is

    sum_h m_h z^h = tr(T(z)^e) - tr(U(z)^e).

In particular the rank modulo p is binom(p+d-1,d)^e - 1, the maximal exponent is e(d-1), and its multiplicity is binom(p+d-1,d)^e - binom(p+d-2,d-1)^e. For q=9, d=3, the multiplicities of 1,3,9,27,81 are **99,128,327,110,64**.

## Fourier and the two zero residues

Put N=q^d-1 and H=F_q^× in F_(q^d)^×. Rows from different H-classes share q^(d-2) neighbors, those in the same class share none unless equal, and each row has q^(d-1) neighbors. Thus AA^T=q^(d-1)I+q^(d-2)(J-B), where B is the indicator of a common class. Its eigenvalues on the principal, H-trivial nonprincipal, and other characters are q^(2d-2), q^(d-2), q^(d-1), respectively. Hence the integer determinant has only p as a prime divisor.

Over the unramified p-adic coefficient ring containing the Nth roots of unity, the multiplicative Fourier matrix is invertible integrally (N is a unit), so each trace-one character sum gives one Smith valuation. Write the character omega^(-a), 0<=a<N, and let s denote the base-p digit sum. The principal character gives exponent e(d-1). For nonprincipal a, take b to be the representative of a modulo q-1 in [1,q-1]. Then

    h(a) = (s(a)-s(b))/(p-1).

Indeed, for b<q-1 the large Gauss sum factors as the trace-one sum times the small Gauss sum, by grouping over trace fibers. Use the Stickelberger digit-sum formula (see [Pál, Theorem 8.6](https://msp.org/ant/2010/4-5/ant-v4-n5-p.pdf#page=45)). If the restriction to H is trivial but the large character is not, all q-1 nonzero fiber sums equal S, while the zero fiber sum excluding 0 equals -(q-1)S, by total character cancellation. The large Gauss sum is then -qS, since the additive character sums to -1 over nonzero elements of F_q. This explains the subtraction of s(q-1)=e(p-1) in this case.

Split a into d blocks of e digits. Each position satisfies sum(input digits)+i=b_digit+p*j with an incoming carry i and outgoing j, and the final outgoing carry is the initial one. The output integer is the sum of the blocks minus (q-1) times the seam carry. Thus for a fixed a there is exactly one surviving sequence once b=0 is excluded: use its unique output b in [1,q-1] and its forced seam. To justify existence, use ordinary digit addition starting at that seam; the specified output congruence forces the actual wrap to return there. The seam is in [0,d-1], and normal base-p carrying keeps this bound at each step. Summing the digit equations shows that the exponent is the sum of the outgoing carries. The all-zero input has no surviving sequence. The all-maximal input (a=N, not a character index) has exactly one, with all carries d-1, and therefore supplies the principal character's exponent instead. Subtracting U removes precisely the output b=0, including any double history at a multiple of q-1. At d=2 its trace is 1+q*z^e, Hardy's two corrections.

Zero carries require each input digit-sum <=p-1, and only the all-zero input is lost. This gives the unit multiplicity. Among unit factors, exactly binom(p+d-2,d-1)^e have trivial H-restriction and are nonprincipal: each position must sum to p-1 to give b=q-1. For nonprincipal characters trivial on H, inverting the character sends h to e(d-2)-h by the Gram identity. For characters nontrivial on H it sends h to e(d-1)-h. The unit census on the latter sector plus the principal character gives the stated top multiplicity.

## Fixed prime and relative degree, growing field exponent

Choose a Smith factor uniformly with multiplicity and write H_e for its exponent. Then

    (H_e - e*(d-1)/2)/sqrt(e*(d+1)*(p+1)/(12*(p-1)))  ->  N(0,1).

Here is a way to check both the Gaussian mechanism and its variance. The nonnegative matrix T(1) has row sum p^d, a positive diagonal, and positive transitions between adjacent states in both directions, so it is primitive. U(1) has row sum p^(d-1): choosing d-1 digits fixes the last digit uniquely modulo p to make the output digit zero. For complex t near 0 the moment generating function from the trace formula is asymptotic to (lambda(t)/p^d)^e, with exponentially small relative error uniformly on a small disk, where lambda(t) is the simple analytic eigenvalue of T(exp(t)) at p^d. This is because the other eigenvalues and the U correction stay strictly smaller in modulus. The quadratic Taylor expansion at t=0 therefore gives the limit once its first two coefficients are found.

To compute those coefficients, replace the d independent uniform blocks in [0,q-1] by independent uniform residues in [0,q-2]; the coupling error is O(d/q), and converting the all-maximal index to principal and choosing b=q-1 instead of 0 on residue zero introduces only exponential errors in the first two moments. The digit-sum of the sum residue is independent of the digit-sum of *each* input block separately, since d>=2 and the sum of the other blocks is uniform on the residue group. Thus the variance of the difference is d+1 times the variance of one residue digit-sum (pairwise independence suffices). A uniform residue differs from e independent uniform digits only by omitting the all-maximal word, giving mean e(p-1)/2+O(e/q) and variance e(p²-1)/12+O(e²/q). Dividing by the p-1 factor in the exponent gives the claimed centering and variance. The two derivatives of log(lambda(t)/p^d) agree with these linear-in-e limits by the uniform analytic error, yielding the stated normal limit.

## Independent checks and archive connections

The calculation below compares three methods: literal elimination over the required prime powers, the digit-sum formula character by character, and the d-state transfer itself. Tested (p,e,d): (2,1,2), (2,1,4), (2,2,3), (3,1,3), (3,1,4), (3,2,3), (5,1,3). The elimination and field routines adapt Hardy's replay. The related [projective and affine incidence Smith literature](https://arxiv.org/abs/math/0312506) analyzes full point/flat matrices; the square matrix here deletes the origin and the hyperplanes through it.

Three archive cross-checks: the [affine-ray complementary Smith law](https://github.com/eliottcassidy2000/math/commit/d816cb45fa0d26bb5fe91ec0760cc85b2f06154d) prompted separating the projective-direction sector rather than treating every Fourier block alike; the [marked backward carry](https://github.com/eliottcassidy2000/math/commit/d5443fd1936234bfce2b126fc924861b25387bbd) suggested retaining the actual wrap state and treating the competing zero representatives separately; the [elliptic quadric Smith multiplicities](https://github.com/eliottcassidy2000/math/commit/00e820f2dcc49ef81fb61e80e2bbde10c0c86e94) suggested checking both the rank and the top multiplicity rather than just the determinant.

```js
function mod(x,q){return ((x%q)+q)%q}
function field(p,e,f){
 const q=p**e,m=Array.from({length:q},()=>new Uint16Array(q));
 function digs(x,k){const a=[];while(k--){a.push(x%p);x=Math.floor(x/p)}return a}
 const d=Array.from({length:q},(_,x)=>digs(x,e));
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  const t=Array(2*e-1).fill(0);
  for(let i=0;i<e;i++)for(let j=0;j<e;j++)t[i+j]+=d[a][i]*d[b][j];
  for(let k=t.length-1;k>=e;k--)for(let i=0;i<e;i++)t[k-e+i]-=t[k]*f[i];
  m[a][b]=t.slice(0,e).reduce((s,z,i)=>s+mod(z,p)*p**i,0);
 }
 for(let a=1;a<q;a++)if(m[a].includes(0,1))throw Error("not a field");
 return {q,m,d};
}
function census(A,p,e){
 let n=A.length,P=p**(e+1),out=[];
 for(let k=0;k<=e;k++){
  let r=0,inv=new Int32Array(P);
  for(let u=1;u<P;u++)if(u%p)for(let v=1;v<P;v++)if(u*v%P===1){inv[u]=v;break}
  for(;r<n;r++){
   let i=r,j=r;
   search:for(;i<n;i++)for(j=r;j<n;j++)if(inv[A[i][j]])break search;
   if(i===n)break;
   [A[i],A[r]]=[A[r],A[i]];
   if(j!==r)for(let h=r;h<n;h++)[A[h][j],A[h][r]]=[A[h][r],A[h][j]];
   const u=inv[A[r][r]];
   for(let h=r+1;h<n;h++)if(A[h][r]){
    const c=A[h][r]*u%P;
    for(let v=r+1;v<n;v++)A[h][v]=mod(A[h][v]-c*A[r][v],P);
    A[h][r]=0;
   }
  }
  out.push(r);
  A=A.slice(r).map(row=>row.slice(r).map(v=>{if(v%p)throw Error("nondivisible");return v/p}));
  n-=r;P/=p;
 }
 if(n)throw Error("residual");
 return out;
}

function transfer(p,e,d){
 let m=[1];for(let a=0;a<d;a++){let n=Array(m.length+p-1).fill(0);for(let i=0;i<m.length;i++)for(let j=0;j<p;j++)n[i+j]+=m[i];m=n}
 let out=Array(e*(d-1)+1).fill(0);
 for(let s=0;s<d;s++)for(let zero=0;zero<=1;zero++){
  let P=Array.from({length:d},()=>Array(out.length).fill(0));P[s][0]=1;
  for(let k=0;k<e;k++){
   let Q=Array.from({length:d},()=>Array(out.length).fill(0));
   for(let i=0;i<d;i++)for(let j=0;j<d;j++){
    let w=0;for(let b=0;b<(zero?1:p);b++)w+=m[p*j+b-i]||0;
    for(let h=0;h+j<out.length;h++)Q[j][h+j]+=w*P[i][h];
   }P=Q;
  }for(let h=0;h<out.length;h++)out[h]+=(1-2*zero)*P[s][h];
 }
 return out;
}
for(const [p,e,f,d] of [[2,1,[0],2],[2,1,[0],4],[2,2,[1,1],3],[3,1,[0],3],[3,1,[0],4],[3,2,[1,0],3],[5,1,[0],3]]){
 const {q,m,d:digits}=field(p,e,f),N=q**d-1;
 const vec=Array.from({length:N},(_,i)=>Array.from({length:d},(_,j)=>Math.floor((i+1)/q**j)%q));
 const A=vec.map(x=>Uint16Array.from(vec,y=>+Array.from({length:e},(_,k)=>x.reduce((s,t,j)=>s+digits[m[t][y[j]]][k],0)%p).every((n,k)=>n===+(k===0))));
 const got=census(A,p,e*(d-1)),expected=transfer(p,e,d);
 const sum=x=>{let s=0;for(;x;x=Math.floor(x/p))s+=x%p;return s};const chars=Array(expected.length).fill(0);chars[e*(d-1)]++;
 for(let a=1;a<N;a++){let b=a%(q-1)||q-1;chars[(sum(a)-sum(b))/(p-1)]++}
 if(String(got)!==String(expected)||String(chars)!==String(expected))throw Error(JSON.stringify([p,e,d,got,expected,chars]));
 console.log([p,e,d,got]);
}

```
