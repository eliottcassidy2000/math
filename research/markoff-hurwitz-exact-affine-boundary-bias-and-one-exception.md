# The first zero gives an exact affine correction to total star-equivalence

This refines the degree-based boundary error in [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5) for diagonal charts with all power maps bijective, or only one exceptional power map. Assume total star-equivalence between their fully triangular F and generalized diagonal G with marked coefficients, and positive exponents on **every** coordinate of the mixed monomial of G, when present. Write t for minus the common constant. The formulas apply also when the constant vanishes, provided these equivalences hold.

## Disjoint boundary bookkeeping

Let C_k(t) count torus solutions to the sum of the first k diagonal terms equal to t, with C₀(t)=[t=0]. At a point of the triangular boundary the first zero is at k+1. Exactly the first k terms survive, their variables are all nonzero, and the remaining n−k−1 variables are free. The mixed term vanishes. By prefix equivalence the triangular boundary count is Σ_{k=0}^{n−1} q^(n−k−1) C_k(t). The diagonal boundary instead sums over every proper support; equivalently take the complete affine diagonal **pure-sum** count and subtract C_n(t). This is the distinction between a first-zero register and a count of surviving coordinates.

## Every power bijective

Put c=q−1 when t=0 and c=−1 otherwise. The count of k nonzero field elements summing to t is

    C_k(t)=((q−1)^k+c(−1)^k)/q.

Include k=0. This follows by convolving the all-ones additive function minus the point mass at zero; multiplication by nonzero coefficients does not change that distribution. The complete affine pure sum has q^(n−1) solutions. Subtracting the disjoint boundary counts and cancelling the common torus count yields

    N(G)−N(F) = −c (q^(n−1)+(−1)^n)/(q+1).

For any nonzero constant the sign is strictly positive at n≥2. If the constant is zero it reverses and the magnitude is q−1 times larger. This does not require the surviving torus polynomial to be irreducible.

## One exceptional power in slot j

Assume n≥2 and all other power maps are bijective. Let μ(t) count the nonzero x with a_j x^e_j=t and let Δ=μ(t)−[t≠0]. Relative to replacing that term by a permutation monomial with the same coefficient, the torus count C_k(t) changes by zero for k<j and by (−1)^(k−1)Δ for k≥j. Indeed the signed difference of the two exceptional distributions has total mass zero; convolution with any nonexceptional nonzero distribution negates it. The complete affine pure sum stays uniform because another power map is bijective. Thus the exact defect becomes

    N(G)−N(F) =
      −c (q^(n−1)+(−1)^n)/(q+1)
      − Δ (−1)^(j−1)(q^(n−j)+q(−1)^(n−j))/(q+1).

In particular, at n=3 and j=1 with t≠0, the deficit is q−1−qΔ. Over F₇ with exceptional exponent 2 this is −1 at t=1 but +13 at t=3. A single square-valued term can therefore reverse the all-unit sign. The coefficient of Δ also displays exactly how moving the marked term changes the boundary.

## Arbitrary exceptional powers, provided one permutation power remains

For each exceptional slot i define the signed additive distribution (D_i=mu_i-1_{F_q^*}), where μ_i is its nonzero-input value distribution including the coefficient. Its total mass is zero. Expand each pure-sum convolution as a permutation baseline plus marked exceptional pieces. For any nonempty set S of exceptional slots, let j=max S and let (D_S) be the additive convolution of its signed distributions. The exact correction to the all-unit affine deficit is the sum over S of

    −(−1)^(j−|S|) · (q^(n−j)+q(−1)^(n−j))/(q+1) · D_S(t).

Indeed the contribution vanishes on prefixes before j; on prefix k≥j it is (−1)^(k−|S|)D_S(t), because every unmarked nonzero permutation convolution negates a mass-zero input. The affine pure sum stays q^(n−1) by the remaining permutation coordinate. Subtract the full torus pure count and add the first-zero weights as before. The interaction knows exactly the **last exceptional index**, not just the number of exceptional powers. Unlike the [quadratic chord interaction](./chord-cap-coupled-switch-interaction-and-finite-triple-exclusion.md), higher marked interactions need not vanish.

The prior [permutation-power bias and coefficient-average result](https://github.com/eliottcassidy2000/math/blob/2e732cf96025925ea4e30bfea0c7434e9d4b24c6/research/triangular-markoff-affine-deficit-permutation-powers-and-reversal.md) is consistent with this expansion: averaging a nonzero exceptional coefficient makes its signed distribution zero, so independent averaging cancels all nonempty S. The expansion also records the individual coefficients and the behavior at zero constant, which an average would lose.

## Replay

For the witness and the exact census, use the prefix-product torus change y_i=x₁⋯x_i. Take F=Σ(x₁⋯x_i)^e_i−t−b x₁⋯x_n and G=Σy_i^e_i−t−b(y₁⋯y_{n−1})^(q−1)y_n. It is a bijection on the torus and its prefix forms are likewise transported. For e=(2,1,5), q=7, b=2, the two affine counts (F,G) are (46,45) at t=1 and (34,47) at t=3; the two torus counts agree and are 28 in both cases. The checks below cover 936 one-exception and baseline instances plus 520 subset-expansion instances, including both b=0 and a genuine mixed term.

```js

function pow(x,e,q){let y=1;while(e--)y=y*x%q;return y}
function calc(q,e,t,b){
 const n=e.length, cnt=[0,0,0,0];
 let X=Array(n).fill(0);
 function visit(j){
 if(j<n){for(let x=0;x<q;x++){X[j]=x;visit(j+1);}return;}
 let P=1,F=-t,G=-t,M=1;
 for(let i=0;i<n;i++){P=P*X[i]%q;F+=pow(P,e[i],q);G+=pow(X[i],e[i],q);M=M*pow(X[i],i===n-1?1:q-1,q)%q;}
 F-=b*P;G-=b*M;
 if(F%q===0){cnt[0]++;if(X.every(Boolean))cnt[2]++;}
 if(G%q===0){cnt[1]++;if(X.every(Boolean))cnt[3]++;}
 }
 visit(0);return cnt;
}
function gcd(a,b){return b?gcd(b,a%b):a}
let tests=0;
for(const q of [3,5,7,11,13])for(const n of [2,3,4]){
 const u=Array.from({length:q-1},(_,j)=>j+1).find(i=>i>1&&gcd(i,q-1)===1)??1;
 for(let j=0;j<=n;j++)for(let t=0;t<q;t++)for(const b of [0,2%q]){
  const e=Array.from({length:n},(_,i)=>i===j?2:i%2?u:1);
  const x=calc(q,e,t,b),B=(t===0?1-q:1)*(q**(n-1)+(-1)**n)/(q+1);
  let d=0;
  if(j<n){const mu=Array.from({length:q-1},(_,i)=>i+1).filter(i=>pow(i,2,q)===t).length;
   d=(-1)**j*(q**(n-j-1)+q*(-1)**(n-j-1))/(q+1)*(mu-(t!==0?1:0));}
  if(x[3]!==x[2]||x[1]-x[0]!==B-d)throw Error([q,n,j,t,b,x,B,d]);
  tests++;
 }
}
console.log(tests,calc(7,[2,1,5],1,2),calc(7,[2,1,5],3,2));

let extraChecks=0;
for(const q of [3,5,7,11])for(const n of [3,4])for(let mask=1;mask<(1<<n)-1;mask++)for(let t=0;t<q;t++){
 const e=Array.from({length:n},(_,i)=>1+((mask>>i)&1)),x=calc(q,e,t,2);
 const c=t===0?q-1:-1;let want=-c*(q**(n-1)+(-1)**n)/(q+1);
 for(let m=mask;m;m=(m-1)&mask){
  let z=Array(q).fill(0);z[0]=1;let j=0,r=0;
  for(let i=0;i<n;i++)if(m>>i&1){
   j=i+1;r++;const D=Array(q).fill(-1);D[0]=0;
   for(let x=1;x<q;x++)D[(x*x)%q]++;
   z=z.map((_,k)=>D.reduce((s,d,l)=>s+d*z[(k-l+q)%q],0));
  }
  want-=(-1)**(j-r)*(q**(n-j)+q*(-1)**(n-j))/(q+1)*z[t];
 }
 if(x[1]-x[0]!==want||x[2]!==x[3])throw Error([q,n,mask,t,x,want]);
 extraChecks++;
}
if(extraChecks!==520)throw Error(extraChecks);

```

This complements the [local torus diagonalization](./triangular-markoff-exact-local-torus-diagonalization.md) and [integral lift-thickness](./markoff-hurwitz-star-equivalence-integral-lift-thickness.md) tests: an exact unit chart does not itself transport the omitted affine strata.
