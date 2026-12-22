# Exact unramified conductor-three Gorenstein order census

December 22, 2026. A separate extension of [Neményi's mixed-residue conductor criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee422e06a2876a0a5e4515ce88fc0bae6c421f6a/research/nemenyi-project03-mixed-residue-gorenstein-conductor-squareclass-wall.md) and the [even-conductor ambiguity law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c5ff99bf3a71c1ac52cb45c4ac9a90142c63e387/research/nemenyi-project03-mixed-residue-trace-collar-ambiguity-quartic-six.md). Counts all actual orders in the first odd-conductor unramified rung with prescribed residue field, including the affine lift digits.

## Theorem

Let L/K be unramified of degree 2h over a complete characteristic-zero local field with residue cardinality Q. Count Gorenstein O_K-orders R⊂O_L with residue field exactly k=F_Q and conductor varpi^3 O_L (varpi a uniformizer of K). For h=1 the count is one, for odd extension degree no such Gorenstein order exists. For h>=2 put P_j=∏_(i=1)^j(Q^i+1), P_0=1.

* Odd residue characteristic: the total is
  Q^(h−1) * (Q^(h−1)+1)(Q^h−1)/(Q−1) * P_(h−2).
* Characteristic two: the total is
  Q^(h−1) * [P_(h−1) + ((Q^(2h−1)−1)/(Q−1)−1)*P_(h−2)].

For (Q,degree)=(2,4),(3,4),(5,4),(2,6),(3,6) the respective counts are 18,48,180,420,4680. These are orders, not isomorphism classes under Galois. The residue condition is intentional: if a larger residue field is allowed, apply the formulas over that unramified subfield and add the other disjoint residue strata.

## Exact local chart

Let F=k_L. As R contains varpi^3 O_L, the initial three residue layers are k, W, U. Here W is the degree-one coefficient space and U the degree-two coefficient space, both k-linear, and 1∈W, W⊂U (because varpi∈O_K). Multiplication requires W*W⊂U, where W*W means span of all products. Exact conductor three requires U⊊F.

The trace pairing duality gives length(O_L/R)=3h and the middle layer dim W=h; then dim U=2h−1. For completeness, choose a dual generator z of valuation −3; R/varpi^3 O_L is self-dual under Tr(zxy) mod O_K. The orthogonal of varpi^i O_L modulo varpi^3 is varpi^(3−i) O_L modulo varpi^3, so the middle layer, paired with itself, has half the residue dimension. This yields h, and the total colength gives the hyperplane U. Odd degrees are excluded by 2 length(O_L/R)=3[L:K].

Conversely ANY such W and U with W*W⊂U produce exactly Q^(h−1) distinct actual orders. Choose k-basis 1,w_2,...,w_h of W, arbitrary integral lifts, and an integral lift basis for U. Generate the order additively by O_K, by varpi*w_i + varpi²*b_i (i>=2), by varpi² times lifted U, and by varpi³ O_L. The b_i are arbitrary elements of F/U (one residue digit each). The base direction 1 is already physically named by varpi in O_K. Multiplication is closed because positive-degree products only test W*W⊂U in degree two; correction digits cannot enter the product before degree three. Choices differ at an actual named gap, not by a basis change. Every order is recovered this way by lifting a basis of W and reducing its correction modulo U. This works in mixed characteristic without pretending the truncated ring has a coefficient field.

These orders have colength exactly 3h and conductor exactly three (U proper). A trace-dual element of exact valuation −3 exists since varpi² O_L is not contained in R, while varpi³ O_L is. Multiplication closure gives zR⊂R^vee, and the half-colength makes the two lattices have equal covolume, so equality holds. Thus this chart is sufficient and necessary.

## Counting projective middle forms

Set U=ker ell with ell a nonzero k-linear functional on F modulo scalar. Write ell(x)=Tr_(F/k)(lambda*x). The condition is that 1 lies in W and W is totally isotropic for b_lambda(x,y)=ell(xy), a nondegenerate symmetric form. In particular Tr(lambda)=0.

Odd characteristic. A nondegenerate even-dimensional symmetric bilinear form has maximal isotropic dimension h or h−1 (peel hyperbolic planes, the anisotropic tail is at most two dimensional over a finite field). Count split lambda lines satisfying Tr(lambda)=0.

For a fixed nontrivial additive character psi of k, write G=sum_(lambda≠0) chi(lambda) psi(Tr(lambda)), where chi is the quadratic character of F. By the usual additive-character orthogonality calculation |G|=Q^h and G is real because −1 is square in F. The quadratic Gauss sum sum_x psi(Tr(lambda*x²))=chi(lambda)G is +Q^h precisely for a split form: a hyperbolic pair contributes Q, the nonsplit plane contributes −Q (equivalently count its norm fibers). Orthogonality of the trace-zero indicator gives sum_(Tr(lambda)=0) chi(lambda)=(Q−1)G/Q, since every nonzero scalar from k is square in F. Thus the number of split trace-zero lambda lines is
 (Q^(2h−1)−1+(Q−1)Q^(h−1))/(2(Q−1))
 = (Q^(h−1)+1)(Q^h−1)/(2(Q−1)).
For each such line the vector 1 is isotropic; W containing it corresponds to a maximal isotropic space in 1^perp/<1>, split dimension 2(h−1). There are 2P_(h−2) such spaces. This follows by double counting pairs (isotropic line, maximal isotropic space) in a split 2r-space: the number of isotropic lines is (Q^(r−1)+1)(Q^r−1)/(Q−1), each maximal isotropic contains (Q^r−1)/(Q−1) lines, and quotient by a line lowers r by one. Multiplication by the lift count proves the formula.

Characteristic two. The diagonal vanishes on H0=ker(x↦sqrt(ell(x²))). This is an alternating hyperplane with radical line k*c, c=lambda^(−1/2): indeed b(c,x)=sqrt(ell(x²)), and b(c,c)=Tr(1)=0 because the degree is even. Every maximal isotropic W contains c, by dimension and passage to the symplectic quotient H0/kc of dimension 2h−2. Since Tr(lambda)=0, 1 lies in H0. If c∈k, equivalently lambda∈k*, the one corresponding projective lambda line allows every symplectic Lagrangian, P_(h−1) choices. Otherwise the nonzero image of 1 in the symplectic quotient must be contained in the Lagrangian, giving P_(h−2). There are (Q^(2h−1)−1)/(Q−1) projective trace-zero lines in total. For completeness, the symplectic Lagrangian count is P_r in dimension 2r by counting incidences with nonzero lines and quotienting, since every line is isotropic. Multiplying by Q^(h−1) proves the second formula. The degree-two case has precisely W=U=k and no lift digits.

## Archival bridges

* [July anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7): a binary form invariant separates hidden geometric cases; here the discriminant selects a complete order chart.
* [August Keller trace-codifferent audit THM-3784](https://github.com/eliottcassidy2000/math/commit/a6739dc02dd7bf5d5baded22ab6f9343b219011d): a fixed top coefficient must remain marked, rather than using whichever degree is leading. Here the degree-two hyperplane and degree-one trace form are distinct layers.
* [March Pfaffian–Betti separation THM-098](https://github.com/eliottcassidy2000/math/commit/ca16a242a6b065d02e98b0f9839b1274d2eb0538): an exact form invariant separates structural phases. Here, in characteristic two, the canonical radical line creates an exceptional projective fiber not determined by the ambient counts.

The atlas's [Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) principle requires retaining named lattice marks. The Q^(h−1) lift bank and canonical radical line are such marks. No global descent or numbered Erdős proof is asserted.

## Replay

Exact finite field checks enumerate W containing 1 and all trace-zero functional lines without assuming the classification. This checks the finite residue chart; the mixed-characteristic construction above proves its integer lifts. The checked pair counts for (p,s)=(2,2),(3,2),(5,2),(2,4),(3,4),(5,4),(2,6) are 1,1,1,9,16,36,105, and the actual-order counts are 1,1,1,18,48,180,420.

```js
function check(p,s){
 const N=p**s,h=s/2;
 function dec(x,n=s){let a=[];for(let i=0;i<n;i++){a.push(x%p);x=Math.floor(x/p)}return a}
 const enc=a=>a.reduceRight((v,x)=>v*p+((x%p+p)%p),0);
 const digits=Array.from({length:N},(_,x)=>dec(x));
 function add(x,y){return enc(digits[x].map((a,i)=>a+digits[y][i]))}
 function scale(x,t){return enc(digits[x].map(a=>a*t))}
 function divtest(poly,d,k){let a=poly.slice();for(let j=s;j>=d;j--){let b=a[j];for(let i=0;i<=d;i++)a[j-d+i]=(a[j-d+i]-b*k[i]+p*p)%p}return a.slice(0,d).every(v=>v===0)}
 let poly;
 outer:for(let f=1;f<N;f++){let a=[...digits[f],1];if(!a[0])continue;for(let d=1;d<=s/2;d++)for(let j=1;j<p**d;j++){let b=[...dec(j,d),1];if(b[0]&&divtest(a,d,b))continue outer}poly=a;break}
 if(!poly)throw Error("field");
 function mul(x,y){let z=Array(2*s-1).fill(0);for(let i=0;i<s;i++)for(let j=0;j<s;j++)z[i+j]=(z[i+j]+digits[x][i]*digits[y][j])%p;for(let t=2*s-2;t>=s;t--)for(let i=0;i<s;i++)z[t-s+i]=(z[t-s+i]-z[t]*poly[i]+p*p)%p;return enc(z.slice(0,s))}
 let spaces=new Map([[Array.from({length:p},(_,i)=>i).join(","),[1]]]);
 for(let d=1;d<h;d++){let next=new Map;for(let [key,basis] of spaces){let v=key.split(",").map(Number),set=new Set(v);for(let x=0;x<N;x++)if(!set.has(x)){let w=[];for(let a of v)for(let t=0;t<p;t++)w.push(add(a,scale(x,t)));w.sort((a,b)=>a-b);let ky=w.join(",");if(!next.has(ky))next.set(ky,basis.concat(x))}}spaces=next}
 let funcs=[];
 for(let x=1;x<N;x++)if(digits[x][0]===0&&digits[x].find(a=>a!==0)===1)funcs.push(digits[x]);
 let pairs=0, hist={};
 for(let l of funcs){let cnt=0;const ell=x=>digits[x].reduce((v,a,i)=>v+a*l[i],0)%p;for(let b of spaces.values())if(b.every(x=>b.every(y=>ell(mul(x,y))===0)))cnt++;pairs+=cnt;hist[cnt]=(hist[cnt]||0)+1}
 let P=r=>Array.from({length:Math.max(0,r)},(_,i)=>p**(i+1)+1).reduce((a,b)=>a*b,1);
 let expected=h===1?1:p===2?P(h-1)+(funcs.length-1)*P(h-2):((p**(h-1)+1)*(p**h-1)/(2*(p-1)))*2*P(h-2);
 if(pairs!==expected)throw Error([p,s,pairs,expected].join());
 return {p,s,poly,spaces:spaces.size,hyperplanes:funcs.length,hist,pairs,orders:pairs*p**(h-1)}
}
console.log([[2,2],[3,2],[5,2],[2,4],[3,4],[5,4],[2,6]].map(x=>check(...x)));
```

## Joint compatibility between different odd-conductor collars

This supplies the extra gluing invariant called for by [Shannon's even-conductor multiway Smith law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/28996f9a0c2d9e763994096f677f98863f6c2538/research/shannon-project03-wild-trace-cut-multiway-smith-and-first-noncollar-count.md), and is independent of the parallel odd-collar count just reported by Gauss.

Write the charts R_i as (W_i,U_i,T_i), where T_i is the middle correction to F/U_i after choosing common lifts of a basis of the middle direction. Let W_* = intersection W_i, h0=dim W_*, and let U_i=ker ell_i. Let L:F→k^b, L(v)=(ell_i(v)) for b charts, and d0=rank L. On W_* choose a common k-basis and integral lifts; the named correction read for chart i on that basis defines a k-linear map T_i:W_*→k. This definition is legitimate in mixed characteristic: A-linear combinations of these common lifts differ by varpi times another lift of an element of W_*, and W_*⊂U_i makes that extra carry invisible in the correction quotient.

The exact common-intersection obstruction is E:W_*→coker L, E(w)=[(T_i(w))_i]. Its rank is independent of the shared lifts because changing a common lift adds an element of image L. The intersection has middle dimension h0−rank E and final dimension 2h−d0. Thus the length over any R_i of its common intersection is exactly
   h−h0 + rank(E) + d0−1.
This is a joint marked compatibility equation, not a sum of pairwise distances. For TWO orders with different U, L is onto, so the distance is h−dim(W∩W')+1; if U coincides, the correction term is the rank (zero or one) of the lift difference on W∩W' and the last term vanishes.

There is also a sharp ring-join firewall: EVERY pair of distinct orders in this conductor-three fixed-residue chart generates an order of conductor exactly two. If U differs, their sum already supplies the full top layer. If U agrees and W differs, the form ell(xy) is nondegenerate and W=W^perp, so some cross product of the two middle spaces supplies the missing top direction. If W and U both agree but corrections differ, subtract two lifts of a shared middle vector and obtain the missing top direction. In all cases the middle span is W+W', which is proper since both contain 1 and have dimension h. Thus conductor neither three nor one but exactly two. For a larger family with at least two distinct charts the join is conductor one iff the middle spaces span F, otherwise conductor two. The pairwise join conductors therefore forget even more information than the common-intersection metric: all pairs look the same regardless of their eventual shared middle span.
