# Exactly three paired marked shifts for the 691 alias

[Euler’s centered readout](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bb8198d6209b30c35fc7e86ca98ab802685c4265/notes/project11-paired-tail-centered-one-read-separation.md) recovers the entire normalized even profile in six shifts if the actual product and sum marks P,S are given. If the goal is **only the hidden twelfth log coefficient**, three paired shifts are necessary and sufficient for [Euclid’s two banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3567e8ab43ef32b97c5f38f917e46306c2877760/notes/project11-irregular-prime-witt-shift-profile-alias.md), uniformly across their integral lifts. No lifted lower moments are needed. Here a paired shift means one corrected marked-tail read per bank at the same centered square argument, with each bank recentered and normalized using its own actual P,S. It concerns the [literal modified Witt read](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/research/project11-irregular-witt-marked-tail-carry-correction.md), not the intact source predicate.

## Three legal square arguments

Write the normalized centered profile of bank A or B as E(x), x=s². Write R for its even product series before multiplying by exp(sT), and let R̄ be the common reduction of the two products mod 691. Thus

    R̄_0,R̄_2,…,R̄_12 = 1,431,519,170,17,334,249.

The degree-six leading terms of E cancel, and all differences are divisible by p=691. Define

    f(x)=(E_A(x)−E_B(x))/p mod p,     deg f≤5.

At order p the logarithm difference is linear: (log R_A−log R_B)/p ≡ (R_A−R_B)/(pR̄). If v_k is the coefficient of x^k in f, the desired coefficient is Σ_(0≤k≤5) m_k v_k, with

    m_k = (2k)! [T^(2k)] R̄^−1,
    (m_0,…,m_5)=(1,520,605,632,58,437).

The following finite-field quadrature identity holds for every polynomial f of degree at most five:

    Σ m_k [x^k]f = 449 f(223) + 66 f(379) + 177 f(553)  (mod 691).

All three arguments are legal: 222²=223, 291²=379, 326²=553 modulo 691. Thus the actual shifts in each bank can be taken at s=222,291,326, with c=s−S/2 modulo p² using the known lift S. Use the actual product P for normalization before comparing. The right hand side reads **114** for A minus B, since v_p(B_12)=1 and the two Q_12 residues are 290 and 665. This calculation does not require the lower coefficients to match at the lifted precision.

The quadrature can be found, rather than guessed: solve the three homogeneous moment equations for the coefficients below the leading term of a monic cubic Q with λ(x^jQ)=0 for j=0,1,2. The answer is Q=x³+227x²+59x+648, with roots the three squares above. Solve the small Vandermonde on those roots for the weights, then the orthogonal recurrence ensures the remaining three moments. One can instead check the six identities directly.

## Why two paired shifts cannot guarantee separation

If λ were spanned by evaluations at at most two arguments (even arguments not constrained to be squares), the Hankel matrix (m_(i+j)) for 0≤i,j≤2 would be a sum of at most two rank-one matrices (columns v(z)=(1,z,z²)). Its determinant is **379** modulo 691. Thus λ is not in the span of any two evaluations, and for any such pair there is a polynomial in their common kernel with λ=114.

The affine ambiguity here is realized by actual label lifts, not merely abstract polynomials. At either fixed residue bank, vary a_i by p h_i. Changes of P/p in relative units, of S/p, and of the five lower even moments divided by p are, up to nonzero row factors, the rows 1/a_i, 1, a_i, a_i³, a_i⁵, a_i⁷, a_i⁹ applied to the h_i. After multiplying the columns by a_i this is the matrix with exponents 0,1,2,4,6,8,10. At the distinct label residues of each bank this matrix has rank seven (exact elimination below). The lower Bernoulli multipliers for degrees 2 through 10 are units at 691. Consequently P,S can be set to the *same* desired lifts in both banks, and the five lower log-difference digits can simultaneously be varied arbitrarily. The top log-difference digit stays 114. The invertible linear series relation above therefore realizes the entire affine hyperplane λ(f)=114. For any two paired arguments there are actual lifts with matching P,S whose corrected normalized profiles agree there. This also covers adaptive two-query choices: choose A first, follow the two queries the procedure would make on agreeing replies, and then realize the matching B replies on those two arguments. It is a lower bound for the specified paired-read model without extra lifted lower moments, not for all possible source observations.

## Three archive draws

- [Gilbreath’s dyadic forecast Hankel rank](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/research/gilbreath_dyadic_forecast_hankel_rank.md) separates the period of a visible clock from the rank of its realization. Here Hankel rank is what forbids reducing the named observable to two shifts.
- [Rule 30’s continued-fraction profile](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/05-knowledge/results/rule30_continued_fraction_2adic_20261113/README.md) recovers a shortest linear relation from a finite prefix without using it to predict the infinite tape. Here the cubic is exact only for the stated six moment coordinates.
- [Twin-sandwich tetrahedral gate](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) shows why a coarser projection can identify two marked states that differ at the next depth. Here the three squares read the marked hidden direction after the low coefficients are allowed to vary.

## Exact replay

```js

function replay(){const p=691, red=x=>((x%p)+p)%p;
function pow(x,n){let r=1;for(x=red(x);n;n>>=1){if(n&1)r=red(r*x);x=red(x*x)}return r}
const inv=x=>{if(red(x)===0)throw Error("zero inverse");return pow(x,p-2)};
function gauss(A,k,solve=false){let a=A.map(r=>r.map(red)),rank=0,where=[];for(let c=0;c<k;c++){let j=rank;while(j<a.length&&a[j][c]===0)j++;if(j===a.length)continue;[a[rank],a[j]]=[a[j],a[rank]];let v=inv(a[rank][c]);a[rank]=a[rank].map(x=>red(x*v));for(let t=0;t<a.length;t++)if(t!==rank){v=a[t][c];a[t]=a[t].map((x,i)=>red(x-v*a[rank][i]));}where.push(c);rank++;}
if(solve&&rank===k)return a.slice(0,k).map(y=>y[k]);return rank;}
const fact=[1];for(let j=1;j<=12;j++)fact[j]=red(j*fact[j-1]);
const R=[1,431,519,170,17,334,249],I=[1];
for(let i=1;i<=5;i++)I[i]=red(-R.slice(1,i+1).reduce((s,x,j)=>s+x*I[i-j-1],0));
const m=I.map((x,i)=>red(x*fact[2*i]));
const Q=gauss(Array.from({length:3},(_,j)=>[m[j],m[j+1],m[j+2],red(-m[j+3])]),3,true);
const roots=Array.from({length:p},(_,a)=>a).filter(a=>red(pow(a,3)+Q[2]*pow(a,2)+Q[1]*a+Q[0])===0);
const sqs=[...new Set(Array.from({length:p},(_,a)=>red(a*a)))].sort((a,b)=>a-b),sqrt=new Map(sqs.map(a=>[a,Array.from({length:p},(_,i)=>i).find(i=>red(i*i)===a)]));
let support,weight;
outer:for(let a of sqs)for(let b of sqs){if(b<=a)continue;let s=a+b,t=a*b,M=[0,1,2,3].map(k=>red(m[k+2]-s*m[k+1]+t*m[k])),D=red(M[1]*M[1]-M[0]*M[2]);if(!D)continue;let u=red((-M[2]*M[1]+M[0]*M[3])*inv(D)),v=red((-M[1]*M[3]+M[2]*M[2])*inv(D));let sq=sqrt.get(red(u*u-4*v));if(sq===undefined||sq===0)continue;let c=red((-u+sq)*inv(2)),d=red((-u-sq)*inv(2));if(!sqrt.has(c)||!sqrt.has(d)||new Set([a,b,c,d]).size<4)continue;support=[a,b,c,d];weight=gauss(Array.from({length:4},(_,j)=>support.map(x=>pow(x,j)).concat([m[j]])),4,true);break outer;}
let rank=[];for(let arr of [[94,24,3],[1,313,15]]){let labels=[...new Set([1,...arr.flatMap(x=>[1,253,437].map(y=>red(x*y)))])];rank.push(gauss([0,1,2,4,6,8,10].map(e=>labels.map(a=>pow(a,e))),labels.length));}
if(!support)throw Error("missing support");
if([0,1,2,3,4,5].some(j=>red(support.reduce((s,x,i)=>s+weight[i]*pow(x,j),0))!==m[j]))throw Error("wrong moments");
const support3=roots, weight3=gauss(Array.from({length:3},(_,j)=>support3.map(x=>pow(x,j)).concat([m[j]])),3,true);
if([0,1,2,3,4,5].some(j=>red(support3.reduce((s,x,i)=>s+weight3[i]*pow(x,j),0))!==m[j]))throw Error("wrong three moments");
const det=red(m[0]*(m[2]*m[4]-m[3]*m[3])-m[1]*(m[1]*m[4]-m[2]*m[3])+m[2]*(m[1]*m[3]-m[2]*m[2]));
return {I,m,Q,support3,sValues3:support3.map(x=>sqrt.get(x)),weight3,det,rank};}
console.log(replay());
```
