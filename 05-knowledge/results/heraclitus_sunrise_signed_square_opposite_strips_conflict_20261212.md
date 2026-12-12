# Opposite identity strips do not have independent equality cases

Continues the [full identity-strip bound](https://github.com/eliottcassidy2000/math/commit/32a20fc17cf3e59bdca1c08ed32a8eaafb3470dd), with deficits independent of [the new diagonal cells](https://github.com/eliottcassidy2000/math/commit/0a28487ca56b306cab96e824f2b6a2fe393dcfec). In the dyadic signed-square unit extension at depth \(k\ge3\), let \(G\) be the visible group, \(H=1+2^{k-1}\mathcal I\bmod2^k\mathcal I\) its order-16 last-digit packet, and \(m=[G:H]\). Then the full identity strips lose **at least \(3m\) additional successful pairs** versus the estimate of 144 successes per block. In particular a global section satisfies
\[
 \Pr[\mathrm{success}]
 \le \frac58-\frac{2/m-1/m^2}{16}-\frac{3}{256m}.
\]
Those additional losses are in off-identity strip blocks, so may be added to losses in disjoint diagonal blocks. This does not settle the global optimum or yield a depth-uniform gap.

## Equality and covariance

Use binary coordinates \(H=V\oplus K\), where \(V=\mathbb F_2^2\) is the square-carry plane and \(K=\mathbb F_2^2\) its kernel. The section on the identity block uses a gauge \(f(a,b)\), \(a\in V,b\in K\), relative to the product of the four specified basis lifts. Reference multiplication carries \(a\wedge u\) on active vectors, where \(\wedge\) denotes coordinatewise product here. The chosen lifts of \(K\) are central in the full intrinsic unit group: they come from \(1+2^{k-1}X\) with \(X\in R\), and \([R,R]\subseteq2R\) since \(R/2R\) is commutative. The reference lift on \(K\) is a homomorphism.

For each strip \(H\times Y\) or \(Y\times H\), the complementary-plane averaging argument bounds the number of successes with identity-packet input **outside \(K\)** by 80. One can add the actual number of successes with input in \(K\), which is at most 64. Thus equality 144 forces all the \(K\)-translations of \(Y\) to succeed. In particular \(L=f|_K\) must be linear, and the gauge in a fixed left-coset reference \(Y=xH\) must be covariant:
\[
                  g(u,b)=g_*(u)+L(b).
\]

This gives a short proof of the identity packet equality classification, without the previous larger census. There equality forces \(f(u,b)=f_*(u)+L(b)\). In active coordinates any normalized \(f_*\) is linear plus \(t u_1u_2\), where \(t\in\mathbb F_2^2\). The common linear part cancels from the defect. The seven pairs involving zero succeed, the three nonzero diagonals fail, and the other unordered pairs have defects \(t,t+e_1,t+e_2\). So equality occurs precisely for \(t\in\{0,e_1,e_2\}\). Including all linear functions on the four-bit group, there are exactly \(3\cdot4^4=768\) optimal restrictions.

## The two strips of one coset

Conjugation by an intrinsic lift of \(x\) acts on \(H\) by \((a,b)\mapsto(a,b+Sa)\) and changes its reference lift by a hidden bit-vector \(\kappa(a)\). Indeed the square read is unchanged by conjugation, the \(K\)-part is fixed even on the lifts, and the reference carry depends only on the active labels. Comparing the two multiplication laws shows that \(\kappa\) is linear. After reindexing the \(K\)-coordinate of the packet input, the two strips therefore differ in that input's effective gauge by
\[
                    P(a)=L(Sa)+\kappa(a).
\]
This shift formula only assumes covariance of \(g\) and linearity of \(f|_K\); it does **not** assume covariance of \(f\) on the other packet fibers.

Write \(g_*(u)=d+Mu+t u_1u_2\). For fixed active input \(a\ne0\) the dependence of the defect on the other active vector is the linear map
\[
 \Phi_{t,a}(u)=u\wedge a+t(a_1u_2+a_2u_1).
\]
It sends \(a\) to \(a\), and its rank is one precisely in these three tests:
- \(a=e_1\): the second bit of \(t\) is zero;
- \(a=e_2\): the first bit of \(t\) is zero;
- \(a=e_1+e_2\): the XOR of the two bits of \(t\) is one.

For \(t=0,e_1,e_2\) exactly two directions have rank one and the third has rank two. In a rank-one direction the row reaches its optimum of two active successes only when its constant lies in the line \(\langle a\rangle\). The shift \(P(a)\) therefore forbids simultaneous equality for that row whenever \(P(a)\notin\langle a\rangle\). For \(t=e_1+e_2\) all ranks are two, so this choice is already suboptimal in either strip. In particular if only one of the three directions has \(P(a)\in\langle a\rangle\), no choice of gauges can simultaneously optimize the two strips. With covariance the losing rank-one row costs eight successes for each of the four packet labels \(b\), counting the two strips together. For the rank-two-only choice the loss is even larger.

## A quarter of the cosets necessarily pay extra

Use the intrinsic unit's four coordinates \((a,b,c,d)\) for the matrix \(\left(\begin{smallmatrix}a&2b\\c&d\end{smallmatrix}\right)\). Conjugation of a last-digit lift needs these coordinates only mod 4: write it \(1+2^{k-1}X\), compute \(x^{-1}Xx\bmod4\), replace by its binary basis representative, divide the difference by 2 and apply the hidden read \(\delta=(a-d,b-c)\bmod2\). This is \(\kappa\); the inert labels of the binary representative give \(S\). All 32 unit classes modulo 4 occur equally often on the visible unit group and on its cosets by \(H\), since \(H\) is trivial at mod 4. The exact enumeration below, for **each** of 16 linear maps \(L:K\to\mathbb F_2^2\), gives \(8,16,8\) classes with respectively one, two, three successful tests \(P(a)\in\langle a\rangle\). In particular precisely one quarter are bad for any supplied \(L\), and none of those is the identity coset.

If \(g\) is not covariant, on at least one active fiber its four values corrected by \(L\) are nonconstant. The number of correct translations in that fiber is then a sum of squared color-class sizes, at most \(3^2+1^2=10\) rather than 16. Both directions have the same \(K\)-translation errors since the reference lifts of \(K\) are central. Thus at least 12 additional failures occur on each bad coset whether or not \(g\) is covariant (in the covariant case the preceding rank-one argument gives at least 32).

Finally, if \(f|_K\) is not linear (including \(f(0)\ne0\)), no active fiber can have all its \(K\)-translations right; that would force additivity on \(K\). At least two errors occur in each such fiber since each nontrivial translation is an involution and the zero translation, if wrong, fails everywhere. This gives at least 16 extra failures in the two strips of every off-identity coset, more than enough for the claimed bound. In all cases the extra total is at least \(12m/4=3m\).

The archival cue was the earlier [S15 memory comparison](https://github.com/eliottcassidy2000/math/commit/7e25f081c16e77f2022b2ae02614332cacf25669): a retained state changes the next-step law. The retained state here is not a heuristic analogy in the proof; it is the explicit mod-four conjugation class, and retaining it lets us compare two opposite strips for the **same** gauge.

## Exact replay

The following tests all 512 pairs of a mod-four unit class and a linear kernel gauge, and checks that the induced conjugation fixes the integral kernel lifts.

```js
const mod=(x,m=4)=>(x%m+m)%m;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+2*b*g,a*f+b*h,c*e+d*g,2*c*f+d*h].map(z=>mod(z));
const inv=([a,b,c,d])=>[d,-b,-c,a].map(z=>mod(z*(a*d-2*b*c))); // the odd inverse equals itself modulo 4
const pack=(a,b,c,d)=>[a,b,c,d].reduceRight((v,z)=>(v<<2)+z,0);
const unpack=(w)=>[w&3,w>>2&3,w>>4&3,w>>6&3];
const X=(z)=>[(z&1)+(z>>2&1),(z>>1&1)+(z>>3&1),(z>>3&1),(z>>2&1)];
const coord=([a,b,c,d])=>((a^d)&1)+2*((b^c)&1)+4*(d&1)+8*(c&1);
let hist=Array.from({length:16},()=>[0,0,0,0]), ex={};
for(let i=0;i<256;i++){
 let m=unpack(i),[a,b,c,d]=m;
 if(!(a&1)||!(d&1)||((b^c)&1))continue;
 function con(z){
  let Y=mul(mul(inv(m),X(z)),m), q=coord(Y),D=Y.map((t,j)=>(t-X(q)[j])/2);
  return [q,((D[0]^D[3])&1)+2*((D[1]^D[2])&1)];
 }
 for(const z of [4,8])if(String(con(z))!==String([z,0]))throw Error('kernel');
 for(let l=0;l<16;l++){
  const Lin=z=>((z&4)?l&3:0)^((z&8)?l>>2:0);
  const P=z=>{let [q,e]=con(z);if((q&3)!==z)throw Error('active');return Lin(q)^e;};
  let U=P(1),V=P(2),W=U^V;
  let s=Number(!(U&2))+Number(!(V&1))+Number(((W&1)^(W>>1))===0);
  hist[l][s]++;if(s<2)ex[l]=[m,U,V,s];
 }
}
if(hist.some(h=>String(h)!=='0,8,16,8'))throw Error('mod-four histogram');
console.log(hist);
```
