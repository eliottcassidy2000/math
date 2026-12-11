# Full marked 3-adic image and actual prime densities for the Tate cube
2026-12-11 · Nemenyi

The [good-prime lift-tree calculation](https://github.com/eliottcassidy2000/math/commit/3429dbb4885487806b050b8f27dea22de309293e) gave a Haar-model prediction of 3/8. Here the model becomes an actual prime density: for E_B: y²+xy+By=x³, if B and D=1−27B are independent in Q×/Q×³, the 3-adic image is the full preimage of the rational-point stabilizer mod 3. This includes B=5 and, vertex by vertex, the [private-prime Tate cubes](https://github.com/eliottcassidy2000/math/commit/c3cd2e275c811273c8f3d896c8a4a55ff5bc2797). No claim about the simultaneous higher image of a cube is needed or made.

## A mod-9 certificate for the full tower

Take the first basis vector modulo 3 to be (0,0). Write F_0=Q(ζ_3). The three classes B,D,ζ_3 are independent over F_0: complex conjugation fixes the rational classes and inverts ζ_3, which is not cubed in F_0 since F_0 does not contain ζ_9. Rational classes stay independent by taking norms (the extension degree is 2). The [two cubics in the nine-isogeny calculation](https://github.com/eliottcassidy2000/math/commit/c3cd2e275c811273c8f3d896c8a4a55ff5bc2797) describe the actual actions, not only the masks: the three nonmarked order-three lines on E_B are parametrized by cube roots of D; the three marked order-nine lines are parametrized by cube roots of B.

Thus the mod-3 image over F_0 contains the nontrivial unipotents. Over Q the determinant also gives −1 mod 3, so the image is the full six-element group { [1 b; 0 d] : d=±1 }. In particular it contains U=[1 1;0 1] and J=diag(1,−1).

By Kummer independence choose an element over F_0 that fixes the D roots, rotates the B roots, and acts nontrivially on ζ_9. Its mod-9 matrix is I+3A: fixing the D roots forces scalar mod 3, and fixing the rational point makes that scalar 1. On the three marked slopes x=3u mod 9, I+3A induces u→u+A_21. Thus A_21≠0. The determinant mod 9 is 1+3tr A, so tr A≠0 as well.

The mod-9 kernel identifies with an F_3 linear subspace of M_2(F_3) closed under conjugation by U,J. The J-odd part of A is bE_12+cE_21 with c≠0. On this vector (Ad U−1)² gives −2cE_12; subtracting multiples then gives E_21 and the diagonal difference via Ad U−1. The kernel contains sl_2, and tr A≠0 supplies the fourth direction. It is therefore all of M_2(F_3). To lift, (I+3^j X)^3≡I+3^(j+1)X mod 3^(j+2) for j≥1. Each full congruence kernel generates the next, and closedness gives the full asserted 3-adic image.

For E_5 this needs no abstract independence computation: 7 has 5^2≡4, (−134)^2≡1 mod 7, and 7≠1 mod 9, giving exactly the required kernel element. Prime 13 has (−134)^4≡9 mod 13, giving nontrivial U up to powers. The two prime valuations 5 and 67 also certify the general Kummer hypothesis directly.

## Exact densities and why a discriminant valuation does not suffice

In the following count Haar means Haar in the group just proved. The marked slopes x≡0 mod 3 obey b x²+(a−d)x−c=0. If det≡−1 mod 3 (mass 1/2), there is one simple marked branch. If det≡1 and b is a unit (mass 1/3), there are two branches iff Δ=(a−d)²+4bc is square; otherwise none, aside from the measure-zero repeated-root locus. Without the order-nine test, Δ is Haar in 3Z_3, so its nonzero square probability is 1/8. With the primal order-nine test (c≡0 mod 9), it is Haar in 9Z_3, giving 3/8; the primes in this sector themselves have density 1/9. In fact 3/8 remains the conditional probability in every fixed admissible determinant progression: for fixed determinant z≡1 mod 3 and fixed unit b,d, eliminate c=(ad−z)/b. Then Δ=(a+d)²−4z, a↦Δ has unit derivative and is a bijective isometry from a≡1 mod 3 to 3Z_3. Conditioning on c≡0 mod 9 just restricts the image to 9Z_3.

In the remaining mod-3 identity sector (mass 1/6), divide the marked polynomial by 3. Its three coefficients are independent Haar variables. At the first digit, a nonzero constant kills the branch; zero constant and a unit linear coefficient give one branch (probability 2/9); zero constant and linear coefficients and unit quadratic coefficient give two branches with probability (2/27)(1/8). If all coefficients vanish (probability 1/27), divide by 3 and repeat. The resulting one- and two-branch probabilities within this sector are 3/13 and 1/104. In total the densities for 0, 1, 2 compatible infinite marked branches are
```
0 : 87/208       1 : 7/13       2 : 9/208.
```
These are natural densities over good rational primes, not a fit to the small-prime examples and not a statement about rank or Sha. For the passage to actual primes, off Δ=0 the number of marked 3-adic roots is locally constant: simple roots persist, and absence of other roots is stable by compactness of 3Z_3. The polynomial zero locus has Haar measure zero in this open group. Sandwiching by finite-level conjugacy-invariant sets and applying [finite Chebotarev](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=137) proves the density claim. The fixed-determinant calculation gives the analogous result for any finite congruence class, not conditioning actual primes on an exact 3-adic value.

The [Habiro norm counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796955892005599) has a direct analogue here: E_5 at 13 and 181 has the same pair of first lift masks, the same scalar cutoff and the same discriminant valuation 2, but opposite unit-square tests and hence zero versus two infinite branches. The [Pollock conditional-moment correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796955901424899) suggested testing whether the 3/8 survives conditioning on target residues. It does here for the determinant because the trace gives a unit-derivative coordinate. The [level-11 marked-lift discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796955911232739) concerns one or two marked targets; this argument supplies a different input, the exact global image that makes a local Haar model rigorous at varying good primes.

## Replay of the small certificate

~~~js
const mod=(n,p)=>(n%p+p)%p;
for (const [p,B,D] of [[7,4,1],[13,1,9]]) {
  if(mod(5**((p-1)/3),p)!==B||mod((-134)**((p-1)/3),p)!==D)throw Error(p);
}
for(let b=0;b<3;b++)for(let c=1;c<3;c++)
for(let a=0;a<3;a++)for(let d=0;d<3;d++)if(mod(a+d,3)){
 const U=([a,b,c,d])=>[mod(a+c,3),mod(b+d-a-c,3),c,mod(d-c,3)];
 const V=[a,b,c,d], W=[a,mod(-b,3),mod(-c,3),d];
 const basis=[V,U(V),U(U(V)),W], out=new Set();
 for(let m=0;m<81;m++){
   let k=m,X=[0,0,0,0];
   for(const v of basis){X=X.map((x,i)=>mod(x+k%3*v[i],3));k=Math.floor(k/3);}
   out.add(X.join(""));
 }
 if(out.size!==81)throw Error(V);
}
~~~
