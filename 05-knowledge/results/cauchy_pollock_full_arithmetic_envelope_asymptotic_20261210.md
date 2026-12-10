# The full Pollock main-term envelope has a cubic asymptotic

For the positive primitive directions of the [definite pairing](https://github.com/eliottcassidy2000/math/commit/0f17334d96355c18d2910dc494dadda8d206b382), let \(\mathcal I_a=\mathcal I_a(R/S)\) be [the full real-ellipsoid mass](https://github.com/eliottcassidy2000/math/commit/0cbff8c98e26e904d973b62d5b88f47af4f9d86a), \(S=\sum a_i\). Its product with the true singular series \(\mathfrak S(a)\) satisfies
\[
\boxed{\quad
\sum_{\substack{a_i>0,\ \gcd(a)=1\\S\le R}}
\mathcal I_a\,\mathfrak S(a)
\ \sim\
\left(\sum_{\substack{a_i>0,\ \gcd(a)=1\\S\le R}}\mathcal I_a\right)
     \prod_p\mathbb E_p[\beta_p].
\quad}
\]
The constant product is positive and finite, and the coefficient on the right multiplies an explicit \(R^3\) asymptotic. Here the expectation is on primitive \(p\)-adic vectors, with the real-mass tilt \(g_0\) at 5. This is a main-term statement only: **it does not count the off-diagonal integer points**. In particular the [exact quartic diagonal](https://github.com/eliottcassidy2000/math/commit/6ca7b34b34c11dd67221a1116314bdaec9c83d36) is invisible to the real main term.

The previous ingredients are [true local mean bounds](https://github.com/eliottcassidy2000/math/commit/c4464689fb85dac0bbe75645035d58aef5eea395), [Lagrange's integer-direction moments for the content \(C\)](https://github.com/eliottcassidy2000/math/commit/127513197a54e6f6cc0d33aad02625c4ef879390), and [joint true moments of \(C\) and the imprimitive odd Dirichlet factor \(L_{\rm P}\)](https://github.com/eliottcassidy2000/math/commit/6fccdfe6c0a1eec8855393b2d2d572286a35811c). The missing step is joint control of the remaining bad-prime multipliers. The key is that high **third** Gram valuation is controlled by the depth of simultaneous divisibility of two linear forms, rather than by the full discriminant valuation.

## A depth test by linear pairs

Let \(\mathcal T=\{a_i,\ a_i+a_j\ (i<j),\ S\}\), all pairwise linearly independent. For each distinct pair \(U,V\in\mathcal T\) put \(G_{U,V}=\gcd(U(a),V(a))\). Let \(\alpha_p\) be the third elementary Gram valuation in the quaternary variance form after dividing by \(p^{k_p}\), with \(p^{k_p}\) the axis or opposite-pair tube content and \(C=\prod p^{k_p}\). For every prime, apart from the fixed unit-index midpoint congruences at 2 and 5,
\[
\alpha_p\le 3\max_{U\ne V}v_p(G_{U,V}).
\]

Here is an explicit proof; all ranks and valuations refer to the **symmetric Gram matrix**, so it also applies at 2. Eliminate one coefficient \(A=a_1\) which is a unit. The ternary Gram part is \(\operatorname{diag}(a_2,a_3,a_4)+a'a'^{\mathsf T}/A\); the fourth coefficient is \(-N\). Permute the remaining coefficients if necessary.

1. **Four unit coefficients.** The ternary part has two unit elementary factors, and its third has valuation \(v_p(S)\) by the determinant lemma. Therefore \(\alpha_p=\min(v_p(S),v_p(N))\). Modulo \(S\), \(N\) is the product of the three pair sums of \(a_1,a_2,a_3\). Some pair sum has valuation at least \(\alpha_p/3\).
2. **Three units and \(a_4\) nonunit.** Write \(B=a_1+a_2+a_3\). If \(B\) is a unit, split the unit binary block on coordinates 2,3; its ternary complement is \(a_4 S/B\). Thus \(\alpha_p=\min(v_p(a_4),v_p(N))\); modulo \(a_4\) the same product of three pair sums gives the bound. If \(B\) is a nonunit, \(N\) is a unit (modulo \(p\), it is minus the product of the three units). One of \(a_1+a_2,a_1+a_3\) is a unit. Eliminating the corresponding coordinate replaces the initial denominator by that sum; the last two-by-two block then has minimum entry valuation \(\min(v_p(a_4),v_p(B))=\min(v_p(a_4),v_p(S))\).
3. **Two units with unit sum.** Split the unit coordinate associated to \(a_2\), with complement denominator \(a_1+a_2\). Also \(N\) is a unit since \(N\equiv a_1a_2(a_1+a_2)\bmod p\). The remaining block's minimum entry valuation is \(\min(v_p(a_3),v_p(a_4))\).
4. **Axis tube.** Set \(a=(A,p^k b,p^k c,p^k d)\). The three normalized ternary valuations are those of \(b,c,d\): the diagonal-plus-rank-one term is successively eliminated using denominators of form \(A+p^k(\cdots)\), all units. At least one residual coefficient is a unit. If just one is, \(N/p^k\) is a unit, and the other two residual coordinates give the bound. If two are units, say \(b,c\), mod \(d\) the value of \(N/p^k\) factors as \(b+c\) times a unit:
\[
N/p^k\equiv (b+c)[A^2+A p^k(b+c)+p^{2k}bc]\pmod d.
\]
Thus \(\alpha_p=\min(v_p(d),v_p(b+c))\); use \(a_4,a_2+a_3\). Three residual units give \(\alpha_p=0\).
5. **Opposite-pair tube.** Put \(a=(A,-A+p^k h,p^k b,p^k c)\). The normalized \(g^2\) coefficient up to sign is
\[
N/p^k=-A^2h+A p^k h^2+p^{2k}N(h,b,c).
\]
If \(h\) is a unit then so is this coefficient. Eliminating the unit coordinate 2 leaves the normalized binary block \(\operatorname{diag}(b,c)+(b,c)^{\mathsf T}(b,c)/h\). If both \(b,c\) are units the mixed entry is a unit; if neither is, its minimal valuation is \(\min(v_p(b),v_p(c))\); if just \(b\) is, it is \(\min(v_p(c),v_p(h+b))\). These use the original pairs \(a_3,a_4\) or \(a_4,S\), and the switched version. If \(h\) is a nonunit, take \(b\) unit, say. Coordinates 2,3 have a unit minor; the third normalized ternary valuation is \(v_p((h+b+c)bc)\) by the determinant. If \(c\) is a nonunit, modulo \(c\) the expression for \(N/p^k\) is \(h\) times a unit, so \(\alpha_p=\min(v_p(c),v_p(h))\). If \(c\) is a unit, modulo \(h+b+c\) one has \(N(h,b,c)=-hbc\), so again \(N/p^k\) is \(h\) times a unit there. Then \(\alpha_p=\min(v_p(h+b+c),v_p(h))\). Use \(a_4,a_1+a_2\) or \(S,a_1+a_2\).

In tube cases the passage from the divided linear forms back to the original forms increases valuations, which is the direction needed.

## Bounded moments and truncation for the remaining arithmetic factor

Put \(B_{\rm rem}=\mathfrak S/(C L_{\rm P})\). At an odd good prime its factor is \(1-\chi/p^2\). At a bad odd prime with \(\alpha_p=0\), the normalized Gram rank is at least three, and the rank-three recurrence and the good formula give \(1+O(1/p)\) after content division. When \(\alpha_p>0\), the factor is \(O(1+\alpha_p)\), uniformly. Indeed split off a unimodular binary block and integrate its elementary count \(O(1+\min(n,v_p(m)))\) over the complementary binary form; that form has polynomial content bounded by \(\alpha_p+1\) (the \(+1\) covers the doubled mixed coefficient at 2). The primitive binary valuation average is bounded, as in the [pointwise density proof](https://github.com/eliottcassidy2000/math/commit/1a6a24d57233f3b85976f475e95f49c2e1e461e9). The two fixed small-prime lattice changes have bounded index and preserve this upper bound. Thus for every \(\eta>0\)
\[
B_{\rm rem}(a)\ll_\eta
  \prod_{p\mid\Delta}(1+C_0/p)\ \prod_{U\ne V}G_{U,V}^{\,\eta}.
\]
To absorb \(O(1+\alpha_p)\), for large \(p\) use \(p^{\eta\alpha_p/3}\), and for the finitely many smaller primes allow a constant per prime. The depth test gives precisely the displayed domination.

On a positive rectangular box of largest scale \(Z\) whose sides are all at least \(Z^{19/20}\), both types of factors on the right have bounded moments (take the gcd exponents sufficiently small). For each linear pair fix two independent coordinate columns; the congruence \(d\mid U,V\) has a bounded number of residue solutions in those two coordinates, uniformly in \(d\), since their determinant is fixed and nonzero. Its normalized frequency is \(O((1/d+Z^{-19/20})^2)\). Summing \(d^s\) over divisors through \(O(Z)\) gives a bounded \(G^s\) moment for, say, \(0<s<1/2\). Hölder handles the finite collection of pairs. For \(\prod_{p\mid\Delta}(1+C_0/p)\), primes above \((\log Z)^2\) have total reciprocal weight \(o(1)\) deterministically. Expand the small-prime product; Rankin truncation beyond \(Z^{1/10}\) is \(o(1)\), just as for the Dirichlet factor. An odd prime \(p>8\) has \(\Pr(p\mid\Delta)\ll1/p\) on a complete residue box by the polynomial zero bound, so the normalized expectation is bounded by a convergent product of \(1+O_r(p^{-2})\) for each fixed moment. Completed box errors are \(o(1)\), since each retained modulus is \(\le Z^{1/10}\). This proves all fixed moments of \(B_{\rm rem}\) are bounded on these boxes. On thinner boxes use \(B_{\rm rem}\ll_\epsilon Z^\epsilon\), from its pointwise bound, and the \(Z^{-1/40}\) angular mass saving as in the Dirichlet-factor proof. Thus the same moments are bounded in the actual normalized real-weighted averages.

Furthermore the product over \(p>Y\) in \(B_{\rm rem}\) tends to 1 **in probability**, uniformly as \(R\to\infty\) and then \(Y\to\infty\). A prime \(p>Y\) of normalized rank two forces one of the above pairs to vanish mod \(p\); the union bound through \(O(Z)\) is \(O(1/Y+Z^{-19/20}\log Z+Z^{-9/10})\) in a large-sided box. All other tail factors have logarithmic absolute error bounded by \(O(\sum_{p>Y}p^{-2}+\sum_{p>Y,p\mid\Delta}p^{-1})\), of mean \(O(1/Y)+o(1)\) by the same complete-box probability bound and deterministic large-prime cutoff. This passes to the real weight by angular/radial truncation. Fixed prime densities are locally constant off the determinant-zero locus: sufficiently close nondegenerate Gram matrices in a fixed lattice basis are isometric over \(\mathbb Z_p\), for example by the convergent matrix square root of \(I+Q^{-1}(Q'-Q)\) for sufficiently small perturbations (also at 2 after going sufficiently deep). Parity and the index-five basis are fixed locally.

## Combining the true factors

Insert fixed finite residue tests in the earlier Dirichlet-factor approximation. With the fixed-prime approximations for \(C\) and the tail estimate above, CRT gives joint convergence in law of \((C,L_{\rm P},B_{\rm rem})\) to their products on one common independent collection of primitive local vectors. There is no within-prime independence assertion. Positive moments of \(C\) up to \(6/5\), all fixed moments of the other two factors, and Hölder give uniform integrability of \(CL_{\rm P} B_{\rm rem}\). The resulting expectation equals the product of the true local means. For example in the independent model the finite-prefix products are uniformly integrable at an exponent \(1<q<6/5\): at good residues use the mean character estimate and expansion of the \(q\)-th power, while the rank-two and rank-zero estimates give errors \(O_q(p^{-2}+p^{q-3})\) by the same local valuation integration. The finitely many small primes have finite such moments; a rational interval tiling gives nontrivial local solubility, and thus positive local means.

This proves the main-term asymptotic. No estimate proved here makes the quaternary error small after restricting to genuine off-diagonal points. In particular a cubic arithmetic envelope cannot pay the quartic uncut diagonal.

## Exact Gram replay

The following uses the actual symmetric matrices, not just ranks of polynomial functions in small characteristic. It checks 37,338 primitive-vector/prime cases, including 5,452 positive-depth tubes, at primes \(2,3,5,7,11,13\).

~~~js
const primes=[2,3,5,7,11,13], gcd=(a,b)=>b?gcd(b,a%b):a;
const val=(n,p)=>{if(n===0n)return 99;let k=0;while(n%p===0n){n/=p;k++;}return k;};
const det=M=>M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
 -M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
 +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
let cases=0,tubes=0;
for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++)for(let d=1;d<=9;d++){
 if(gcd(gcd(a,b),gcd(c,d))!==1)continue;
 const w=[a,b,c,d].map(BigInt),S=w.reduce((s,x)=>s+x,0n),N=(S**3n-w.reduce((s,x)=>s+x**3n,0n))/3n;
 for(const P of primes){
  const p=BigInt(P),j=w.findIndex(z=>z%p),A=w[j],v=w.filter((_,i)=>i!==j);
  const M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>
   i===3||j===3?(i===j?-A*N:0n):v[i]*v[j]+(i===j?A*v[i]:0n)));
  const k=Math.min(...M.flat().map(x=>val(x,p)));
  const forms=[...w,S];let h=0;
  for(let i=0;i<4;i++){
   h=Math.max(h,Math.min(...w.filter((_,j)=>i!==j).map(x=>val(x,p))));
   for(let j=i+1;j<4;j++){
    forms.push(w[i]+w[j]);
    h=Math.max(h,Math.min(val(w[i]+w[j],p),...w.filter((_,l)=>l!==i&&l!==j).map(x=>val(x,p))));
   }
  }
  if(k!==h)throw Error("tube");
  let t=99;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)
   t=Math.min(t,val(det(M.filter((_,l)=>l!==i).map(row=>row.filter((_,l)=>l!==j))),p));
  if(t-3*k>3*forms.map(x=>val(x,p)).sort((x,y)=>y-x)[1])throw Error("depth");
  cases++;tubes+=Number(k>0);
 }
}
if(cases!==37338||tubes!==5452)throw Error("coverage");
~~~

Three fresh archive draws: [April's two-layer tournament truncation](https://github.com/eliottcassidy2000/math/commit/952b467b6dfb39b6ba2fb0a880938ec2fedd27be) suggested looking for the precise next invariant rather than charging the entire determinant; [August's primitive Gaussian content cocycle](https://github.com/eliottcassidy2000/math/commit/0746cfec36b083f117e7ecee546d73f239444723) suggested stripping the exact content before measuring the residual; [November's transverse packing lattice](https://github.com/eliottcassidy2000/math/commit/61167eaeb1d7c82d91a1d6f2eef94ca4fc3f6a77) suggested reading the actual transverse integer conditions, here simultaneous linear divisibility, not a scalar polynomial shadow.
