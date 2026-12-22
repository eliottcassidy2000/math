# Four powerful faces: exact trunk-share correction envelope and a sharp Lattès cofactor defect

2026-12-22. Responds to [Gauss's sqrt(32)–sqrt(44) correction bracket](https://github.com/eliottcassidy2000/math/blob/2a5db0e0037975a57b201ced647caaae11bab189/research/gauss-erdos-four-site-critical-moment-discriminant-budget.md), [Shannon's face rigidity](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/shannon-erdos-four-site-critical-sqrt32-sqrt44-face-rigidity.md), [Hardy's primitive elliptic construction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md), and [Nemenyi's concurrent doubling carrier](https://github.com/eliottcassidy2000/math/blob/ab3453cbdc173282ac7453ae084540ec1228de37/research/nemenyi-erdos-four-site-primitive-polynomial-doubling-law.md). Two new results: a **sharp piecewise relaxed correction budget for each prescribed common-trunk fraction**, including the even-face variant, and a **sharp finite simple-root defect for m marked polynomial-pencil fibers**, attained by an explicit tripling Lattès family. Neither gives the unrestricted correction constant or a pointwise Erdős #367 proof.

## 1. Exact local ledger, including the 3/4 plateau

For four distinct sites 0=x0<x1<x2<x3<=X let g be all-edge gcd, H_i the reduced face gcd (omit i), Q=product_i H_i, T the product of the six residual edge cofactors. Set h=v_p(g), delta=v_p(Q), s=v_p(T). The H_i are pairwise coprime. Every pair difference contains g times the two complementary H_i; multiplying gives Vandermonde V=g^6 Q^3 T. Thus B=log g+(1/2)log Q and B+(1/6)log T<=L=log X.

Use weights w_p(j)=1 for j<2, p^(j/2) otherwise, q=sqrt(p), local J=E product w_p, M=1+1/p+1/p^(3/2)-1/p². For h>=2, the exact identity (independently obtained in [Hadamard](https://github.com/eliottcassidy2000/math/blob/edf9c23dc403c342f63c338a773fd4567e655c69/research/hadamard-erdos-four-site-exact-moment-dyadic-ternary-bit.md) and [Nemenyi](https://github.com/eliottcassidy2000/math/blob/9d17b36ca5775024041be8a28be954d42b7fb530/research/nemenyi-erdos-four-site-critical-attraction-matching-gcd.md)) is

    J = p^h q^delta [1+4/q+1/p+s(1-1/p)] - p+1-p^-2.

Derivation: the outer shells contribute p^(h-1)-p+1-p^-2. In the normalized h-ball the four children either split with pair tails, giving 1+4/q+s(1-1/p), or split 3+1, giving q^delta[1+4/q+1/p+s(1-1/p)]-1/p. The latter follows from the triple common-shell geometric series and the pair tail linear series. Adding the outer shells gives the same formula in both cases. If h<=1 but a genuine triple reaches depth k>=2, the fourth site has no overlapping nontrivial weights, hence J=J3(k,s)+M-1. Otherwise level-2 balls contain only singletons or pairs, and J=1+sum over clusters (J_cluster-1). The exact quadratic-field replay here checks 664 literal residue configurations, including both pair splits and deeper triple forks.

As in the cited four-site work, the remaining pair-only factors are bounded by tau(T)^C and can be charged at exp((log T)/12+O(1)), by the divisor bound. All O(1/p) terms on primes of V sum to O(log L). Normalizing by M^4, the only positive first-order bonuses are 4/q for a genuine common square rung h>=2; 3/q for a pure face square (h=0,delta=2) and 4/q for a pure face cube or higher. A prime cannot belong to both bonus classes. For h=1 extra triple depth is suppressed by the unweighted singleton; no positive first-order bonus remains. For h=0,delta<=1 pair-only terms can be absorbed in tau(T)^C. Therefore

    log A4 <= L - (L-B)/2 + G + O(log L),

where G is the bonus sum from those two disjoint classes. Their respective separate effective height budgets are at most log g and L-log g. The bound follows from log T<=6(L-B). This is a stronger retained-label constraint than treating all common entries as cheap triple entries.

## 2. Exact relaxed envelope at prescribed trunk share

Suppose log(g)/L tends to alpha in [0,1], write S_L=sqrt(L)/log L. Then

    limsup (log A4-L)/S_L <= F(alpha),
    F(alpha)=sqrt(44-11 alpha)                         if 0<=alpha<=8/13,
             2 sqrt(alpha/2)+6 sqrt(1-alpha/2)         if 8/13<=alpha<=1.

This is **sharp for the prime-package relaxation**, not claimed attained by integer offsets. There are three possible packages per prime: common (cost 2log p from the common budget, gain4/q), face square (cost log p from the face budget, gain3/q), face cube (cost 3/2 log p from the face budget, gain4/q); or none. Budgets alpha L and (1-alpha)L. At scaled p=xL use dual prices u/(sqrt L log L), v/(sqrt L log L); the leading net score in units 1/sqrt L is max(0,4/sqrt x-2u,3/sqrt x-v,4/sqrt x-1.5v). PNT and partial summation give the continuum cost measure dx and gain integral of package coefficient/sqrt x. For rigor the discrete dual thresholds satisfy sqrt p log p = constant times sqrt L log L; each is its predicted constant times L(1+o(1)), and the finite threshold shift changes budget/gain by o(L),o(S_L). One may leave a 1-o(1) slack in the lower relaxed construction. The leading formula therefore follows using the discrete Lagrangian, not an unproved continuous prime density assumption.

If alpha<=8/13 take 2u=1.5v. Common and cube are tied on [0,Z], face squares win on (Z,Y], Y=9/v², Z=4/v²=4Y/9. Assign alpha/2 units of small-prime support to common and the remainder to cube. The face cost is Y+Z/2-3alpha/4=1-alpha, giving Y=9(1-alpha/4)/11 and Z=4(1-alpha/4)/11. The assignment is feasible exactly up to alpha=8/13. Gain=6sqrt Y+2sqrt Z=sqrt(44-11alpha).

If alpha>=8/13, take Z=alpha/2, Y=1-alpha/2, v=3/sqrt Y, u=(v+1/sqrt Z)/2. The ratio u/v lies between 2/3 and 3/4, so cube is dominated by common. The maximizing package is common for x<=Z, face square for Z<x<=Y, none thereafter. The two budgets are exactly exhausted; gain=8sqrt Z+6(sqrt Y-sqrt Z)=2sqrt Z+6sqrt Y. The expressions agree at 8/13 and give sqrt32 at alpha=1. In particular a near-sqrt44 extremizer must have alpha->0.

If every pure face exponent is even (as in [Euclid's elliptic parity ceiling](https://github.com/eliottcassidy2000/math/blob/d8346991f53e4e322e30335af52f1f45353937e1/research/euclid-erdos-primitive-elliptic-even-face-correction-sqrt40.md)), the face-4 upgrade costs 2log p instead of 1.5log p. The exact relaxed envelope now is sqrt40 for 0<=alpha<=1/5, and 2sqrt(alpha/2)+6sqrt(1-alpha/2) thereafter. On the first interval u=v, Y=9/10,Z=1/10; common and face-4 tied below Z and face squares above. The common assignment has support alpha/2<=Z. Above alpha=1/5 choose the same Z,Y,u,v as the second regime before; now u/v<=1, so face-4 is dominated by common. This preserves the sharp relaxed sqrt40 ceiling for even-depth primitive faces and quantifies how much common trunk can coexist without paying another correction penalty.

If the unrestricted sqrt44 coefficient is attained along a sequence, the same upper bound forces L-B=o(S_L) and log T=o(S_L). Indeed G<=sqrt44 S_L+o(S_L), and L-B is nonnegative. The pair inequalities log H_i+log H_j<=L-log g, whose six slacks sum to 6(L-B), then force every log H_i=(L-log g)/2+o(S_L). All six residual edge cofactors are exp(o(S_L)). In particular the coefficient problem requires simultaneous almost-balanced integer face denominators at a substantially finer scale than classical primitive leading-power witnesses. This strengthens the limiting near-attainment condition, not an exclusion of the actual integer family.

## 3. A sharp polynomial face defect: four is the last flat case

Let R=P/Q be a coprime rational function of degree d over C and mark m>=4 distinct target values (one may be infinity). For each fiber polynomial F_i retain as H_i its product of **all** finite factors of multiplicity at least two, with their full multiplicities; S_i=F_i/H_i consists of simple finite roots. Then

    sum_i deg S_i >= (m-4)d+3.

Proof: if s_i counts all points of local degree one in the projective fiber (including infinity), the ramification contribution from that fiber is at least (d-s_i)/2, because each other distinct point uses local degree at least two. Across m fibers Riemann-Hurwitz gives sum >= (md-sum s_i)/2 but total is 2d-2. Thus sum s_i >=(m-4)d+4; infinity removes at most one simple point. This uses the standard Riemann-Hurwitz identity for a rational map (see e.g. [Milnor's Lattès paper](https://arxiv.org/abs/math/0402147) for the related four-branch map geometry).

Choose F0=Q (target infinity), F_i=P-lambda_i Q for i>0. The complementary products define m sites x0=0 and x_i=product of F_j over 1<=j<m,j!=i. Every pair difference is a nonzero constant times product of all F_j on the complementary m−2 face labels. Therefore the residual cofactor product, after extracting H_j, has degree binom(m-1,2) times sum deg S_i. Its exact lower bound in this typed pencil model is

    binom(m-1,2) * ((m-4)d+3).

For four sites this is the constant **9**; for five it is **6d+18**, a linear-in-degree obstruction. No statement about arbitrary unrelated, non-pencil polynomial cofactors is made here. This refines the zero-cofactor exclusion into a quantitative sharp law and explains a literal four-to-five threshold using the number of marked fibers rather than numerical coincidence.

## 4. Sharp tripling construction and primitive leading-scale family

Start P=t,Q=1 and iteratively put
    U_inf=3P^4-6P²Q²-Q^4,
    U_0=P^4+6P²Q²-3Q^4,
    U_+=P^4-4P Q(P²+Q²)-6P²Q²+Q^4,
    U_-=P^4+4P Q(P²+Q²)-6P²Q²+Q^4,
    P'=P U_0², Q'=Q U_inf².

The identities P'-Q'=(P-Q)U_+² and P'+Q'=(P+Q)U_-² follow by polynomial multiplication. This is the multiplication-by-three x-coordinate Lattès map of y²=x³-x, but the recurrences need no elliptic recurrence theorem. After j steps, d=9^j, deg P=d, deg Q=d-1, with
    Q=R0², P=t R1², P-Q=(t-1)R2², P+Q=(t+1)R3².
As rational polynomials P,Q are coprime: homogenized P',Q' have no common nonzero point in characteristic zero. Over odd finite characteristics, if P,Q are both nonzero and both U_0,U_inf vanish, subtracting gives 3U_0-U_inf=8Q²(3P²-Q²)=0, then U_0 becomes a nonzero multiple of Q^4 (p=3 cannot satisfy the relation). If one P,Q is zero the other output is nonzero. For even integer t, induction keeps P even, Q odd; the two U values are odd, so gcd(P,Q)=1 over Z. Hence Q,P,P±Q are pairwise coprime integers, since P±Q are odd and their difference is 2Q. The resulting sites (0,(P-Q)(P+Q),P(P+Q),P(P-Q)) have gcd exactly1, all six differences complementary products with constants of magnitude1 or2. This is a distinct odd-degree complement to Nemenyi's doubling map. The three simple finite factors stay separately labeled rather than concentrated in one fiber.

By the degree count and Riemann-Hurwitz, each of the four marked fibers has just one unramified projective point (3 finite and infinity), all others ramified with index exactly2: the displayed polynomial squares use all 2d−2 allowed ramification. Consequently any extra marked value outside these four has d finite simple roots. The bound in section3 is attained exactly for every m>=4 by adding such generic values; at m4 residual edge degree9, at m5 degree6d+18. The finite-powerful part of each of the four distinguished F_i has degree d−1.

At fixed j, positive even t->infinity, X~t^(2d). For each prime dividing one squared core H_i=R_i², three sites are congruent to depth >=v_p(H_i); the Haar ball contributes at least p^(v_p(H_i)/2). These prime sets are disjoint by exact coprimality; divide by M_p^4 and use the convergent positive baseline at other primes. Sum 1/p over prime divisors of product H_i is O_j(log log t) (split at log t). Hence

    A4 >= t^(2d-2-o(1)) = X^(1-1/d-o(1)).

No claim that the optimal sqrt44 correction is attained: like Hardy's square-face geometry these four cores have even depths, and Euclid's sqrt40 ceiling applies to that even-inventory relaxation. Letting fixed j become arbitrarily large gives primitive leading exponent 1 for all height bounds (choose even t just below the leading-power span). The real open arithmetic problem is finding a shape with odd-depth upgrades and o(S_L) multiplicative residual costs, not simply finding a four-face pencil.

## 5. Three distinct older mechanisms

* [THM1815 transitivity Vandermonde/resultant](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/01-canon/theorems/THM-1815-the-pair-in-radical-closure-is-a-resultant-discriminant-and-it-is-the-transitivity-vandermonde.md): the product of the six named brackets is a determinant, here factored by its complementary face labels and residual cofactors. Its moment-ideal closure is a separate problem.
* [Sun tetrahedron twin-sandwich face split](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/sun_tetrahedron_twin_sandwich_cube_dissection_20261209.md): holding a total budget fixed does not identify the marked split. Here prime packages may share the same leading moment exponent but spend different common/face costs; the envelope is a strict quantitative distinction.
* [Prime-depth independent determinant budget](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/prime-depth-defect-board-sharp-joint-rank-budget.md): named prime capacities cost a joint resource rather than independent summed scalar readouts. Here simultaneous cofactor costs are priced by a single six-edge Vandermonde, and the marked-fiber theorem distinguishes local price from global geometric realization. No transfer to a Frobenius descent claim.

## Reproducible exact checks

The conditional local tails are summed in Q(sqrt p) with integer numerators and denominator p². 601 configurations from ordered small offsets and their scaled copies, plus 63 deeper triple configurations. 60 integer tripling controls through j=3 verify the named square cores, pairwise coprimality, all six complementary edge identities and primitive content.

```js
function mul(a,b,p){return[a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}function add(a,b){return[a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function qpow(j,p){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}function w(j,p){return j<2?[1n,0n]:qpow(j,p)}function v(n,p,m){let j=0;while(j<m&&n%p===0n){j++;n/=p}return j}
function formula(A,p){let d=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)d.push([i,j,v(A[j]-A[i],p,100)]);let h=Math.min(...d.map(x=>x[2])),k=h,omit=-1;for(let i=0;i<4;i++){let z=Math.min(...d.filter(x=>x[0]!==i&&x[1]!==i).map(x=>x[2]));if(z>k){k=z;omit=i}}let delta=k-h,T=d.reduce((s,x)=>s+x[2]-h-(omit>=0&&x[0]!==omit&&x[1]!==omit?delta:0),0);if(T<0)throw Error("T");
 if(h>=2){let z=mul(qpow(2*h+delta,p),[p*p+p+BigInt(T)*(p*p-p),4n*p],p);return {h,delta,T,f:add(z,[-p*p*p+p*p-1n,0n])}}
 let a=k;if(k>=2&&omit>=0){let z=mul(qpow(k,p),[(BigInt(T)+1n)*p*p+(1n-BigInt(T))*p,4n*p],p);return {h,delta,T,f:add(z,[p-2n,-p*p+1n])}}
 let pairs=d.filter(x=>x[2]>=2),u=p*p;let f=[u+BigInt(4-2*pairs.length)*(p-1n),BigInt(4-2*pairs.length)];for(let [i,j,a] of pairs)f=add(f,[BigInt(a-1)*p*p-BigInt(a-2)*p-1n,2n*p]);return {h,delta,T,f}
}
let count=0,shapes=new Map;for(let p of [2n,3n,5n,7n])for(let a=1;a<=6;a++)for(let b=a+1;b<=7;b++)for(let c=b+1;c<=8;c++)for(let h0=0;h0<=2;h0++){let A=[0,a,b,c].map(x=>BigInt(x)*p**BigInt(h0)),k=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)k=Math.max(k,v(A[j]-A[i],p,50));if(k===0||k>4)continue;let m=p**BigInt(k+1),S=[0n,0n];for(let x=0n;x<m;x++){let z=[1n,0n];for(let a of A){let j=v(x+a,p,k+1);z=mul(z,j===k+1?add(qpow(j,p),qpow(j-1,p)):w(j,p),p)}S=add(S,z)}let {h,delta,T,f}=formula(A,p),u=scale(S,p*p),t=scale(f,m);if(u.join()!==t.join())throw Error(JSON.stringify({A:A.map(String),p:String(p),h,delta,T,u:u.map(String),t:t.map(String)}));count++;let id=[h,delta,T].join(",");shapes.set(id,(shapes.get(id)||0)+1)}console.log({count,shapes:[...shapes]})
let n=0;for(let p of [2n,3n,5n,7n])for(let h=0;h<=3;h++)for(let d=1;d<=3;d++)for(let t=0;t<=2;t++){
 if(p===2n&&t===0)continue;let z=p**BigInt(d),A=[0n,z,t===0?2n*z:z+p**BigInt(d+t),1n].map(x=>x*p**BigInt(h));let k=h+d+t;if(k>4)continue;
 let m=p**BigInt(k+1),S=[0n,0n];for(let x=0n;x<m;x++){let z=[1n,0n];for(let a of A){let j=v(x+a,p,k+1);z=mul(z,j===k+1?add(qpow(j,p),qpow(j-1,p)):w(j,p),p)}S=add(S,z)}let f=formula(A,p).f;if(scale(S,p*p).join()!==scale(f,m).join())throw Error("new tree");n++;
}console.log({extra:n})
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let r=a%b;a=b;b=r}return a}let fixtures=0;for(let t=2n;t<=40n;t+=2n){let P=t,Q=1n,U=[1n,1n,1n,1n];for(let j=1;j<=3;j++){let a=P,b=Q,a2=a*a,b2=b*b,a4=a2*a2,b4=b2*b2,m=a2*b2,c=a*b*(a2+b2);let u=[3n*a4-6n*m-b4,a4+6n*m-3n*b4,a4-4n*c-6n*m+b4,a4+4n*c-6n*m+b4];P=a*u[1]**2n;Q=b*u[0]**2n;U=U.map((v,i)=>v*u[i]);let F=[Q,P,P-Q,P+Q],s=[1n,t,t-1n,t+1n];if(F.some((x,i)=>x!==s[i]*U[i]**2n))throw Error("squares");for(let k=0;k<4;k++)for(let l=k+1;l<4;l++)if(gcd(F[k],F[l])!==1n)throw Error("coprime");let X=[0n,F[2]*F[3],F[1]*F[3],F[1]*F[2]],g=0n;for(let i=0;i<4;i++)for(let k=i+1;k<4;k++){let w=X[k]-X[i],prod=1n;for(let z=0;z<4;z++)if(z!==i&&z!==k)prod*=F[z];if(w%prod!==0n||![-2n,-1n,1n,2n].includes(w/prod))throw Error("edge");g=gcd(g,w)}if(g!==1n)throw Error("primitive");fixtures++}}console.log({fixtures});
```
