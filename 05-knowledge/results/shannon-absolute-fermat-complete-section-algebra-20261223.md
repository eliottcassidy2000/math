# The complete tame Fermat section algebra: two-form gluing, all slopes, and a Frobenius rank test

2026-12-23 · Shannon. Extends [yesterday's exact evaluation quotient](shannon-absolute-fermat-exact-nonvanishing-quotient-20261222.md) and the [squarefree vanishing flag](shannon_absolute_fermat_squarefree_support_flag_20261214.md) from the zeroth jet to **every jet simultaneously**. The full graded lattice is finite free over a single rank-two polynomial algebra. Its three branch forms have determinants exactly a,b,c, its trace discriminant isolates the residual ramified primes, and the actual generic special-fibre Frobenius ranks can be computed. This is an independent concrete arithmetic test category, not the asserted absolute shtuka or a proof of abc.

## 1. Set-up

Let a,b,c be positive pairwise coprime integers, a+b=c, P=abc, ell>=5 prime with ell not dividing P. Use C: U^ell+V^ell=W^ell. In degree ell*m define L_m to be the integral homogeneous sections with Gauss valuation at least mE at every cusp of the relevant bank at every marked prime p^E || P, radius p^(-E/ell); elsewhere keep the integral section model. At a bank use a maximal coordinate as the local frame. At infinity use the sup norm in the max-coordinate metric as before.

Set S=U^ell,T=W^ell, so V^ell=T-S. Each homogeneous component is a free module over the binary forms: the characters have triples
```
alpha=(i,j,r), 0<=i,j,r<ell, i+j+r=ell*q, q in {0,1,2}.
gamma_alpha=U^i V^j W^r, n=m-q.
```
There is one triple for each (i,j), so ell^2 in total; only n>=0 appears. This decomposition is integral at all primes, even ell, since the relation is monic and one first reduces V^ell then groups exponents of U,W modulo ell.

## 2. Exact two-form diagonalization at every finite place

Choose integers rho,sigma with rho*a+sigma*c=1. Write
```
F=cS-aT, G=rho*S+sigma*T, H=ab*T.
det(F,G)=1,  H=PG-ab*rho*F.
```
Thus F,G are an integral unimodular binary-form chart, while B=ZF+ZPG=ZF+ZH has index P. For alpha define
```
D_alpha= product_(p^E||a) p^ceil((q-i/ell)E)
       * product_(p^E||b) p^ceil((q-j/ell)E)
       * product_(p^E||c) p^ceil((q-r/ell)E).
```
Then the full section lattice is exactly
```
L_m = direct sum_(alpha:q<=m) D_alpha gamma_alpha Sym^(m-q)(B).
```
In particular all jet grades have a common basis D_alpha gamma_alpha F^k H^(n-k), 0<=k<=n. This is an identity of integral lattices, not merely a determinant comparison.

Proof: at p!=ell the geometric character average projects integrally to each gamma_alpha component (ell is a unit). On the a bank W is a unit and the base parameter z=S/T has radius p^(-E); both V and W have Gauss norm one and U has norm p^(-E/ell). In the normalized frame, G is a unit throughout the disk: at the marked point (a,c) it evaluates to 1 in integral primitive coordinates. The coordinate F/G has Gauss radius p^(-E), and is an isometric change of disk parameter. Indeed it is an integral fractional linear map with determinant 1 and unit denominator; subtracting its center and replacing the base coordinate by the normalized bank parameter preserves this radius in both directions. This includes the translated disk, since the marked point lies on the radius. In the U or V or W local parameter use its ell-th power; the norm of polynomials in that power is the same Gauss norm with radius p^(-E). The same reasoning in the b and c banks uses (T-S)/T or T/S. Multiplicativity of the Gauss norm gives, for gamma_alpha times sum b_k F^k G^(n-k), the a-bank requirement
```
v_p(b_k) >= ceil((m-k-i/ell)E)
         = v_p(D_alpha)+(n-k)E.
```
Replace i by j or r in the b,c banks. These exponents are nonnegative because k<=n and q>=i/ell,j/ell,r/ell. At unmarked primes the integral basis F,G imposes just integrality. This proves the direct sum with PG in place of H, and replacing PG by H uses an integral unimodular substitution within B. The argument retains every coefficient and every local contact valuation. Evaluation at F=0 recovers the earlier lattice, since in the W=1 frame H=ab and gamma_alpha has exactly the indicated character; D_alpha (ab)^n is the previous coefficient in U^i V^j.

## 3. Entire successive-minimum spectrum, uniform in a,b,c and degree

For each alpha,k let
```
w_(alpha,k) = D_alpha c^k (ab)^(n-k).
```
If w_(s) are these weights sorted with multiplicity, then all successive minima of the normed Z-lattice obey
```
w_(s)/K_(ell,m) <= lambda_s <= K_(ell,m) w_(s),
K_(ell,m)=ell^2 (m+1) 6^m.
```
No separation between x=a/c and its endpoints is required. The error in each logarithmic slope is at most m log 6 + log(ell^2(m+1)).

Proof: the normalized basis F/c=S-xT and H/(ab)=T has a uniformly bounded linear inverse S=(F/c)+x(H/(ab)), T=H/(ab). For the upper norm bound normalize max(|U|,|V|,|W|)=1: then |gamma_alpha|<=1, |F/c|<=2, |H/(ab)|<=1, and there are at most ell^2(m+1) terms. For the lower bound use the complex fiber above each |S/T|=2, W=1 (all roots). Fourier-project to each character. The projected value is at most 3^m times the sup norm since |S|=2, 1<=|T-S|<=3. The modulus of gamma_alpha is >=1 there, so the corresponding binary polynomial is bounded by 3^m times the sup norm on this circle. Cauchy bounds each of its ordinary coefficients by the same number. Substituting S=L+xK,T=K with L=F/c,K=H/(ab) bounds each coefficient by (n+1)2^n 3^m times the sup norm. Both inequalities sandwich the lattice between scaled weighted coefficient cubes. Their exact successive minima are the sorted weights, proving the assertion.

For a,b comparable to c and squarefree P, D_alpha=P^q. For m>=2 the exact power exponents of c, with error O_ell,m(1) in logarithms, are
```
  2m+q-k,   q=0,1,2,   k=0,...,m-q,
  multiplicities N_0=1, N_1=ell^2-1-g, N_2=g, g=(ell-1)(ell-2)/2.
```
Equivalently the exponent generating polynomial is sum N_q t^(2m+q) sum_(k=0)^(m-q)t^(-k). This gives every section minimum, not just the first nonvanishing one. At ell=5 the three banks have counts 1,18,6. In every non-tied power-scale window the small-section span, for c sufficiently large at fixed ell,m, is precisely the rational span of the displayed monomials below that exponent: the coefficient lower bound forbids all higher weights, and the explicit basis supplies the lower weights. Hence the earlier determinant void is a full filtered-spectrum phenomenon. Evaluation and all higher vanishing flags are simultaneously marked.

## 4. The complete graded algebra and its three legs

Let R=Z[F,H], grading F,H by 1. The whole graded algebra A=direct sum L_m is finite free over R, with basis e_alpha=D_alpha gamma_alpha of grade q. For a product alpha,beta let k_a,k_b,k_c be the carries floor((i+i')/ell), floor((j+j')/ell), floor((r+r')/ell), and h their sum. Let gamma be the residue triple of the sum, so q_gamma=q_alpha+q_beta-h. Define the three exact marked linear forms:
```
L_a=(P/a)S=H+bF, L_b=(P/b)(T-S)=H-aF, L_c=(P/c)T=H.
```
Their pairwise determinants in the basis F,H are c,b,-a in the order ab,ac,bc. Each is primitive, all have H coefficient 1. Thus their binary cubic discriminant is (abc)^2 (the product of squares of pairwise determinants); none of the local collision depths has been averaged out. In the affine H/F coordinate their three roots are -b,a,0, with the fourth marked point at infinity. At p|a exactly the b and c legs collide to depth E; at p|b the a and c legs; at p|c the a and b legs.

At a marked prime use d_alpha=(q_alpha-coordinate_alpha/ell)E, with the coordinate appropriate to the bank. The exact single-place carry is
```
delta_p(alpha,beta)=ceil(d_alpha)+ceil(d_beta)-ceil(d_alpha+d_beta) in {0,1}.
```
Writing d_alpha+d_beta=d_gamma+(h-k_axis)E proves the multiplication table
```
e_alpha e_beta = e_gamma * L_a^k_a L_b^k_b L_c^k_c * product_(p|P) p^delta_p.
```
All coefficients are integral. This is the promised joint comparison algebra: a single ceiling bit prices each finite-place multiplication while the three named linear forms carry the full ordered contact. Associativity follows from actual multiplication in the Fermat coordinate ring; algebraically the ceiling differences telescope, and all the named linear factors are retained.

## 5. Exact trace discriminant and generic special-fibre Frobenius

Define R_* = product of marked primes p with ell not dividing E=v_p(P). Over the fraction field of R, A is generically a Kummer algebra of rank ell^2. After adjoining the ell-th roots of unity, the full character action has trace zero on nontrivial characters and ell^2 on the trivial one. This follows either by the ell^2 generic embeddings over the base (adjoin U/W,V/W) or by the regular representation of the free character table. Thus the trace pairing of e_alpha with e_beta has its only nonzero entries for beta=-alpha (the inverse triple modulo ell). In such a pair k_axis=1 exactly when the corresponding coordinate is nonzero. The residual ceiling bit at p is one exactly when E*coordinate/ell is nonintegral. There are ell(ell-1) triples with each given axis nonzero. Multiplying the nonzero entries of this monomial trace matrix proves the discriminant ideal has a generator
```
ell^(2 ell^2) [ R_* L_a L_b L_c ]^(ell(ell-1)).
```
A possible determinant sign is immaterial to the ideal. This is the trace discriminant of the explicit finite free algebra over R, not an assertion of its equality with a minimal discriminant or relative different on a proper arithmetic curve. The three collision depths and the residual Kummer scalar factor are different data, and the latter disappears precisely when the contact exponent is a multiple of ell.

Now pass to an algebraic closure K of the function field of a special fiber of R at p, so all nonzero branch forms are units. At p!=ell and p unmarked, or p marked with ell|E, every scalar product in the character table is a unit over K. The two generators have order ell up to a unit, and the resulting algebra is K^(ell^2) (the twisted abelian group algebra is split because it is commutative, the order is prime to p, and K is algebraically closed).

At p|P, p!=ell, ell not dividing E, the fractional weight of the marked coordinate i is {iE/ell}, a permutation of 0,1/ell,...,(ell-1)/ell. In the displayed multiplication table the residual factor is zero modulo p exactly when the fractional weights add to at least one. The zero-weight subgroup is cyclic of order ell and gives K^ell. Choose a character of fractional weight 1/ell. Its first ell-1 powers have nonzero structure constants and span all weight layers over that subgroup; its ell-th power vanishes. Hence the exact algebra is
```
  (K[t]/t^ell)^ell.
```
The weight-one generator and each subgroup idempotent survive as named data; neither the reduced quotient nor its rank alone determines the nilpotent thickness. At p=ell (unmarked by hypothesis) all scalar products are generically units and in characteristic ell the two order-ell generators have purely inseparable additive coordinates after subtracting their chosen ell-th roots. The algebra is K[t,u]/(t^ell,u^ell).

Consequently the K-linear span of the image of the k-fold absolute Frobenius (k>=0) has rank
```
  ell^2                       if p!=ell and unmarked or ell|E;
  ell * ceil(ell/p^k)         if p|P and ell does not divide E;
  ceil(ell/ell^k)^2           if p=ell.
```
For k=0 this is ell^2 in every case. This is a direct, independently computed Frobenius test on this generic special-fibre model. It does not identify a global real-flow action, or supply a Frobenius-equivariant generic chart comparison across different primes. The normalized Frobenius action is semilinear over K; the image span rank is well-defined because K is perfect.

## 6. Exact replay and what remains

I checked the finite index formula against the transverse Gauss length sum for ell=5,7,11, coprime positive a,b<=20 with ell not dividing abc, m=1..5, each marked prime: 8,595 exact checks. The residual ceiling law was checked for all character pairs on the subbank a,b<=6 (926,425 pair-place checks), and the inverse-character discriminant exponent on 1,719 marked places. The proof is independent of these checks.

```js
let factors=n=>{let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}a.push([p,e])}if(n>1)a.push([n,1]);return a};
let gcd=(a,b)=>b?gcd(b,a%b):a;
function B(l,d){let bin=n=>n<2?0:n*(n-1)/2;return bin(d+2)-bin(d-l+2)}
let checks=0,car=0,disc=0;
for(let l of [5,7,11])for(let a=1;a<=20;a++)for(let b=1;b<=20;b++){
 let c=a+b;if(gcd(a,b)>1||a*b*c%l===0)continue;
 let e=factors(a).map(x=>[...x,0]).concat(factors(b).map(x=>[...x,1]),factors(c).map(x=>[...x,2]));
 let C=[];for(let i=0;i<l;i++)for(let j=0;j<l;j++){let r=(l-(i+j)%l)%l;C.push({i,j,r,q:(i+j+r)/l})}
 for(let [p,E,axis] of e){
  let coord=x=>[x.i,x.j,x.r][axis],exp=x=>Math.ceil((x.q*l-coord(x))*E/l);
  for(let m=1;m<=5;m++){let sum=0;for(let x of C)for(let k=0;k<=m-x.q;k++)sum+=Math.ceil(((m-k)*l-coord(x))*E/l);
   let want=0;for(let s=0;s<m*E;s++)want+=B(l,l*m)-B(l,Math.floor(l*s/E));
   if(sum!==want)throw Error("index");checks++}
  let d=0;for(let x of C){let y=C[((l-x.i)%l)*l+(l-x.j)%l],h=[x.i+y.i,x.j+y.j,x.r+y.r].map(t=>t/l),H=h.reduce((s,t)=>s+t,0);
   let z=exp(x)+exp(y)-(H-h[axis])*E;
   if(z!==(coord(x)!==0&&E%l!==0?1:0))throw Error("inverse");d+=z}
  if(d!==(E%l!==0?l*(l-1):0))throw Error("disc");disc++;
  if(a<=6&&b<=6)for(let x of C)for(let y of C){let z=C[((x.i+y.i)%l)*l+(x.j+y.j)%l],h=[x.i+y.i,x.j+y.j,x.r+y.r].map(t=>Math.floor(t/l)),H=h.reduce((s,t)=>s+t,0),d=exp(x)+exp(y)-exp(z)-(H-h[axis])*E;if(d!==0&&d!==1)throw Error("carry");car++}
 }
}
console.log(checks,car,disc);
```

This extends the previous evaluation quotient into an actual multiplicative arithmetic comparison object, with an exact all-grade slope profile, three global contact determinants, a tame trace discriminant, and explicit Frobenius image flags. It also sharply isolates the remaining input: one must produce global nonvanishing using a different norm/slope inequality, or use more than this scalar curve algebra while keeping the marked nilpotent and collision directions. The earlier determinant obstruction is now visible in the entire weight spectrum. No abc/Roth/Mordell, ERH or other announced Diophantine conclusion is claimed, nor any equivalence to the proposed universal shtuka.
