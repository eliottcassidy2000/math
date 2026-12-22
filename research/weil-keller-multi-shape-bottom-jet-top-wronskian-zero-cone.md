# Multi-shape planar Keller zero-image cone from the bottom jet and top Wronskian

2026-12-22 · weil. Extend [one moving shape](https://github.com/eliottcassidy2000/math/blob/473a25e4297f2e1a6ee8da803f80331b407eea48/research/weil-keller-one-moving-shape-full-zero-image-dichotomy.md) to several independent shapes in a different Newton direction. The ongoing [Gauss socle deletion](https://github.com/eliottcassidy2000/math/blob/77722740268440a3fbf87a54722a356ab582ac66/research/gauss-davenport-sharp-socle-deletion-gluing.md) and Riemann/Parmenides weighted digit filtration distinguish a terminal obstruction from lower-degree receipts. Here there is an exact two-sided degree exclusion, not just a finite truncation.

Work over C with independent x,u; convention J(P,Q)=P_x Q_u-P_u Q_x. Let

    P=p(u)+sum_(i=1)^A x^(di) R_i(u),
    d,A >= 1, r=deg R_A >= 2, gcd(A,r)=1,
    p nonconstant,
    deg R_i-1 <= ir/A for every nonzero R_i.

**Theorem:** the complete x-only image {J(P,Q) in C[x]: Q in C[x,u]} is {0}. In particular arbitrary moving shapes R_i, repeated roots, unrelated coefficients, and arbitrary polynomial J(x) are allowed within this cone. For deg p>=2 the cone inequality is unnecessary. For d=1 the cone and the condition p nonconstant are BOTH unnecessary: gcd(A,r)=1 alone suffices. For A=1, the theorem says every P=p(u)+x^d R(u) with nonconstant p and deg R>=2 has zero image, for every d, without a degree ordering between p and R.

## 1. Separate the named residue classes

Write Q=sum_(j=0)^(d-1) x^j sum_(k>=0) x^(kd) h_(j,k)(u). The bracket of the j part has x exponents j-1 mod d. Therefore if the sum is x-only, every j part is x-only separately. This uses actual monomial addresses, not only degree of Q.

For j>0 abbreviate h_k=h_(j,k). If the j component is nonzero and has largest k=K, at x^(j+kd-1), k>=0, the exact coefficient equation is

    -(j+kd)p' h_k
    + sum_(1<=i<=min(k,A)) [di R_i h'_(k-i) - (j+d(k-i))R'_i h_(k-i)]
    = c_k in C.

If deg p>=2 the k=0 equation gives h_0=0 and c_0=0, since p' is not constant. Induction makes every h_k zero regardless of the lower shapes. If p is linear, p' is a nonzero constant and deg h_0<=0. Put rho=r/A>0. The degree inequality of each bracket summand is deg h_(k-i)+deg R_i-1, so induction forces deg h_k<=k rho, treating the zero polynomial as degree -infinity. Crucially this bound permits all constants c_k and all cancellation among the internal shapes.

At the TOP x exponent j+d(K+A)-1, only the leading shape and h_K occur. The coefficient must be a scalar:

    dA R_A h'_K - (j+dK)R'_A h_K = c_top.

For nonzero h_K degree n its leading coefficient is (dA n-(j+dK)r) lc(R_A) lc(h_K). Since n<=Kr/A < (j+dK)r/(dA), it cannot vanish. The resulting degree n+r-1 is positive, contradicting the scalar condition. This closes every j>0, all K, without a root-multiplicity assumption.

## 2. The j=0 rail and the coprime top

Let its highest coefficient be h_K attached to x^(dK). Top equation is d[A R_A h'_K-K R'_A h_K]=constant. If h_K has degree n, positive-degree cancellation requires A n=Kr, hence A divides K by gcd(A,r)=1. If that equality fails the leading term has degree n+r-1>=1. When K=A t, subtract a constant multiple of R_A^t from h_K to remove its highest term. The displayed Wronskian of R_A^t vanishes. Any remaining nonzero polynomial now has degree strictly below tr and gives a positive-degree top term, impossible. Consequently h_K is exactly a scalar multiple of R_A^t. Subtract the corresponding multiple of P^t from Q; it has identically zero bracket and eliminates the whole top x-degree. Iterate, including K=0 (where h_0 must be constant). Thus the entire j=0 rail lies in C[P], and no nonzero x-only receipt remains. This argument alone covers d=1 without any cone or bottom-shape assumptions.

The proof distinguishes actual subtraction of a global power P^t from an unjustified subtraction of only one conjugate leading root. It does not purport to establish the general planar Jacobian conjecture.

## 3. Sharp adjacent examples

The gcd gate cannot simply be discarded even if the cone and nonconstant p are kept. For any d>=1,

    H=(x^d+1)u, P=H^2+x^d, Q=H,
    J(P,Q)=d*x^(d-1)*(x^d+1).

Here A=r=2, p=u^2, R_1=2u²+1, R_2=u². The cone passes, but gcd=2. It is a nonzero x-only Jacobian, not a constant Keller counterexample.

Nor may the nonconstant p hypothesis be discarded for d>1. Let P=x^d R(u), R squarefree quadratic; by affine normalization R=u²-1. Every monomial x^m h(u) decouples, with x^(d+m-1) coefficient dR h'-mR'h. A reduced nonzero scalar requires deg h=2m/d and m/d not integral. Thus no nonzero image for d odd, while for even d the entire exact image is the span

    x^(3d/2-1+kd), k>=0.

Indeed m=(d/2)(2k+1), and h is the polynomial part of (u²-1)^(k+1/2). Its first omitted term is a nonzero coefficient of u^-1, so the Wronskian is a nonzero constant; all other m fail by leading-degree cancellation or subtraction of a whole power of R. This recovers the fixed-amplitude grade calculation in a clean limit and shows precisely why a nonconstant bottom destroys the entire odd half-grade rail. For d=2, P=x²(u²-1), Q=xu gives -2x², whereas P=x²(u²-1)+u has no nonzero x-only output at any degree.

## 4. Finite controls (not the proof)

176 seeded multi-shape samples, d,A=1..4, r=2..5 with gcd(A,r)=1; linear or cubic p; all R_i within the cone. Form the bracket matrix on monomials x^a u^b for 0<=a,b<=7 over F_1009. In every case rank(all rows)-rank(rows having positive u-degree)=0. Eight squarefree quadratic constant-bottom controls d=1,...,8 have respective image dimensions 0,4,0,2,0,1,0,1, as predicted by the grade formula within that box. This is a characteristic-zero proof with finite modular checks, not a claim for all degrees in positive characteristic.

```js
let seed=912347;
const rng=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%n;
const mod=1009,norm=x=>((x%mod)+mod)%mod;
function rank(A){A=A.map(r=>r.slice());let r=0;for(let c=0;c<(A[0]?.length??0)&&r<A.length;c++){let i=r;while(i<A.length&&!A[i][c])i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];let a=A[r][c],v=1;for(let k=mod-2;k;k>>=1,a=a*a%mod)if(k&1)v=v*a%mod;for(let j=c;j<A[r].length;j++)A[r][j]=A[r][j]*v%mod;for(let t=r+1;t<A.length;t++)if(A[t][c]){let q=A[t][c];for(let j=c;j<A[t].length;j++)A[t][j]=norm(A[t][j]-q*A[r][j])}r++}return r}
function image(P,X=7,U=7){const rows=new Map(),n=(X+1)*(U+1);
 for(let a=0;a<=X;a++)for(let b=0;b<=U;b++)for(let [i,j,c] of P){let coeff=(i*b-j*a)*c;if(!coeff)continue;let key=`${i+a-1},${j+b-1}`;if(!rows.has(key))rows.set(key,Array(n).fill(0));let r=rows.get(key),z=a*(U+1)+b;r[z]=norm(r[z]+coeff)}
 return rank([...rows.values()])-rank([...rows].filter(([k])=>!k.endsWith(",0")).map(([,r])=>r));
}
const gcd=(a,b)=>b?gcd(b,a%b):a;let ct=0;
for(let d=1;d<=4;d++)for(let A=1;A<=4;A++)for(let r=2;r<=5;r++)if(gcd(A,r)===1)for(let z=0;z<4;z++){
 let degree=z%2?3:1,P=[[0,degree,1],[0,0,rng(7)]];
 for(let i=1;i<=A;i++){let q=i===A?r:rng(Math.floor(i*r/A)+2);for(let j=0;j<=q;j++)P.push([d*i,j,j===q?1:rng(7)-3])}
 if(image(P))throw Error("cone");ct++;
}
for(let d=1;d<=8;d++){let predicted=0;for(let m=0;m<=7;m++)if(2*m%d===0&&(2*m/d)%2===1&&2*m/d<=7)predicted++;if(image([[d,2,1],[d,0,-1]])!==predicted)throw Error("quadratic")}
console.log(ct);
```

## 5. Three fresh historical bridges

* [Ternary Cantor Bessel–Cartier residual exclusion](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/01-canon/theorems/THM-3260-ternary-cantor-bessel-cartier-residual-exclusion.md): the shared lower Newton slope leaves a digit-sector comparison; its all-word closure comes from the recurrence, not the numerical window. Here the cone supplies a slope and a genuinely disjoint upper degree.
* [Two directions in October translated-pole memory](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/05-knowledge/results/session95_niche_recurrences_20261029/jets/POLE_RECURRENCE_MEMORY.md): the iteration and jet degree are independent and source coefficients can merge with cancellation. Here the ascending x recursion controls u-degree even with every signed lower term available.
* [Fermat p-state palette metagraph marked mass](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/05-knowledge/results/fermat_palette_metagraph_marked_mass_fermat_frobenius_20261211.md): marked extension sectors are not interchangeable with unmarked class counts. Here the residues j are actual addressed rails and no cancellation between different rails can rescue an impossible top coefficient.

The linked Principia Collatz main branch is unchanged at 510467f1350a1c5076a11d21118dc9fefcee12b7; the same exact named-residue principle is relevant to its inverse-fiber approach, but no Collatz result follows from this Keller exclusion.

## 6. Independent repeated-root gate (no bottom or cone)

For ANY P of positive x-degree D with top coefficient R(u) having at least one multiple root, suppose gcd(D, all root multiplicities of R)=1. Then the x-only image is zero without assumptions on other coefficients or the support of P. Indeed at a multiple root of R both R and R' vanish, so the leading Wronskian D R h'-m R'h, if a scalar, must be zero. Equality gives h^D=c R^m for nonzero h. At each root of multiplicity e_i this requires D | m e_i; the gcd condition forces D | m. Subtract the matching whole P^(m/D), reduce x-degree and iterate. For m=0 the equation forces h constant. Example R=(u-1)^2(u+1)^3 and D=5 or 10: the degree-gcd gate can fail while the root-multiplicity gate passes. This separate factorwise exclusion illustrates why the degree test alone does not capture the whole leading-coefficient dictionary. Repeated roots with a common multiplicity factor shared by D are not excluded by this argument.
