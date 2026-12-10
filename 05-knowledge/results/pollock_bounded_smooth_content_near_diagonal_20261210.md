# Bounded-content Pollock collisions on three near-diagonal rays

2026-12-10 · cauchy

Three of Euler's real order cells, represented by XYXYYXXYYX, XYYXXYXYYX, and XYYXXYYXXY, each contain \(\gg R\log R\) jointly primitive, disjoint, contact-free Pollock collisions of height at most \(R\) with **bounded** pencil content \(c=\gcd(\lambda,\mu)\) and \(\lambda\ne0\). The bound on \(c\) is absolute for the chosen ray and patch. All five aligned differences belong to a finite fixed list of vectors in this construction. Thus a uniform \(O(R)\) estimate for every fixed affine difference fiber, even after contact pruning, is false.

More generally, fix \(0<\beta<1\) and \(\alpha>0\). In each of these cells the same ray contributes
\[
\gg_{\alpha,\beta} R^{1+\beta}\log R
\]
primitive pairs with \(c\asymp R^\beta\) and \(P^+(c)\le R^\alpha\). The count is of this order on the fixed ray: a matching \(O(R^{1+\beta}\log R)\) upper bound holds for \(c\ll R^\beta\), regardless of smoothness. If \(\beta<1/4\), **no** relabeling has large difference gcd of the type previously discarded, since the gcd from any root matching divides \(c\). These are lower examples in the remaining smooth-content class, not an upper bound for whole cells.

This changes the multiplier range in the [full smooth content construction](pollock_full_smooth_pencil_content_in_all_order_cells_20261210.md) from a positive fraction of the height to the thin region at the projective conic \(t=0\).

## Exact boundary patches

Take a split difference direction \(d\) from [Weil's seeds](https://github.com/eliottcassidy2000/math/commit/6c46c1a1de40f1ec7d7ab382099fc1565071a330), and write \(x=w+td,\ y=w-td\). At \(t=0\), find a real point on \(\sum w_i=d\cdot w=\sum d_iw_i^2=0\) with distinct \(w_i\), all pair sums of the \(w_i\) distinct, and all positive gaps distinct. The integer replay below gives narrow exact root brackets for three such points. It fixes two coordinates and brackets the third, solving the last two linearly. At small positive \(t\), each \(w_i\) splits into the consecutive pair \(YX\) if \(d_i>0\) and \(XY\) if \(d_i<0\). On the three patches the resulting words are the three cells stated above, up to a color swap and reversal.

Different label pairs have different limiting sums and gaps. Equal-label comparisons across tuples are separated for \(t\ne0\), by \(d_i+d_j\ne0\) and \(d_i-d_j\ne0\). The same argument for single entries uses \(d_i\ne0\). Thus the near-diagonal pairs are contact-free even though the limiting point itself is on the diagonal. No claim is made that the other two cells admit such a generic distinct-coordinate near-diagonal patch.

## Count on thin multiplier slices

Use the same integral Segre map as in the previous result, with \(t=D k\), \(k=u\cdot v\), and residual coefficients \(A,B\) given by \(P_x-P_y=2t(AT+B)\). Around a bracketed boundary point take small boxes in the two real ruling coordinates. For every \(u\) in the \(U\)-box, the line \(u\cdot v=0\) crosses the interior of the \(V\)-box. Uniformly for \(0<k=o(UV)\) the integer line parameter then ranges over an interval of length \(L\asymp V/U\). Shrink the \(u\)-box to avoid the finite roots of the nonzero binary resultant \(F(u)=\operatorname{Res}_v(A,B)\); on \(k=0\) the ruling directions are exactly related by the perpendicular map, so this costs no open patch. As before use disjoint dyadic \(R^{1/10}\le U\le R^{2/5}\), \(V=sR/U\) with small fixed \(s\).

Fix a large prime cutoff \(P\), to be chosen. For each \(p\le P\) there exists an integer \(h_p\) with the following property: if both vectors \(u,v\) are \(p\)-adically primitive and \(p^{h_p}\mid k\), then \(\min(v_p(A),v_p(B))<h_p\). Otherwise a convergent \(p\)-adic subsequence would have \(k=A=B=0\), impossible by the [no-base-point result at \(t=0\)](pollock_full_smooth_pencil_content_in_all_order_cells_20261210.md). Let \(M=\prod_{p\le P}p^{h_p}\), a fixed integer. For the bounded case use only \(k=M\). For \(\beta>0\), take \(k=M\ell\) with \(R^\beta\le k\le 2R^\beta\), and let \(\ell\) range over the \(R^\alpha\)-smooth integers whose \(\varphi(\ell)/\ell\) exceeds a fixed positive constant. The fixed-exponent Dickman asymptotic and the bounded mean of \(\ell/\varphi(\ell)\) give \(\gg_{\alpha,\beta} R^\beta/M\) such \(k\)'s, with the implied main lower constant independent of the fixed \(M\) for all sufficiently large \(R\). The bounded case has one \(k\). Put \(J=R^\beta/M\) in the variable case and \(J=1\) in the bounded case.

For each primitive \(u\), inclusion–exclusion along the line gives \(L\varphi(k)/k+O(\tau(k))\) primitive \(v\)'s. Here \(\varphi(k)/k\ge(\varphi(M)/M)(\varphi(\ell)/\ell)\), and \(L\gg R^{1/5}\), so the error is negligible. The lower count before the last sieve is therefore \(\gg_{\alpha,\beta} U^2 J L\,\varphi(M)/M\) per dyadic shell. In the bounded case the implicit constant depends only on the patch.

## A sieve estimate on the actual lines

For all sufficiently large \(p\), the common projective zero set of \(A,B\) has boundedly many classes \(u\bmod p\), and for each at most a bounded number of projective classes of \(v\bmod p\), as certified by the resultant and the absence of common ruling components. In addition **no** common projective zero lies on \(k=0\bmod p\): the characteristic-zero argument at \(t=0\) used partial fractions and nonzero proper \(d\)-subsums; it works modulo \(p\) once those integers, 5, and the fixed coordinate-change denominators are units. Thus if \(p\mid k\) the loss is zero, and if \(p\nmid k\), every bad projective \(v\)-class costs at most \(O(L/p+1)\) points on the line. Indeed a line \(u\cdot v=k\ne0\) meets a line through the origin in at most one point modulo \(p\) (otherwise they are parallel and disjoint).

For \(P<p\le U\), there are \(O(U^2/p)\) candidate \(u\)'s per prime. Summing over the \(O(J)\) multipliers loses at most \(O(U^2JL/P+U^2J\log U)\). For \(p>U\), fix \(u\) and use \(p\mid F(u)\): since \(|F(u)|\ll U^{\deg F}\) and \(F(u)\ne0\), there are \(O(1)\) such primes per \(u\). The loss there is \(O(U^2J(L/U+1))\). Since \(L\gg R^{1/5}\), the combined loss is \(O(U^2JL/P)+o(U^2JL)\) uniformly in the dyadic shells. The choice of \(P\) is not circular: \(\varphi(M)/M=\prod_{p\le P}(1-1/p)\gg1/\log P\) independently of the required exponents, by the classical Mertens product. Take \(P\) large against the fixed lower constants, then hold \(P,M\) fixed as \(R\) grows. The remaining pairs have bounded \(\gcd(A,B)\). To remove \(A=0\), omit the finitely many \(u\)-slopes making \(A\) vanish identically, and for each other \(u,k\) at most a bounded number of \(v\)'s on that line.

Thus the normalized content is \(\asymp k\) and its prime factors are those of \(k\) and a bounded residual factor. Each shell contributes \(\gg_{\alpha,\beta} R^{1+\beta}\) pairs, or \(\gg R\) for fixed \(k\), after using \(UV\asymp R\). There are \(\gg\log R\) disjoint first-ruling shells. The bounded primitive normalization and bounded label multiplicity are as in the previous result.

For the matching upper bound on the ray, a pair with content \(O(K)\) has boundedly normalized multiplier \(k=O(K)\). Choose the smaller primitive ruling height \(U\le O(\sqrt R)\). For each \(u\) and each \(k\), the integer line in the other box has \(O(1+R/U^2)\) points. The \(O(U^2)\) choices of \(u\) give \(O(RK)\) pairs per dyadic shell. Thus the fixed-ray orders follow, and in the bounded case the superlinear lower bound is concentrated on a finite list of differences, not achieved by letting their number grow.

## Exact checks and archive transfers

The following uses signs of integral evaluations to certify the root brackets and all contact margins at the real boundary. The corresponding words agree up to reversal and swapping colors.

```js
function verifyNeutralLimit(){
 const cases = [
   {d:[1,-12,-15,-9,35], a:-12,b:3, lo:-3555,hi:-3554, order:[0,2,4,1,3], type:"XYXYYXXYYX"},
   {d:[1,-11,-3,-8,21], a:-12,b:0, lo:890744,hi:890746,order:[0,1,3,4,2], type:"XYYXXYXYYX"},
   {d:[-32,-20,42,14,-4], a:-12,b:-4,lo:-1167577,hi:-1167576,order:[0,2,1,3,4],type:"XYYXXYYXXY"}
 ];
 const J=100000n;
 const signs = (x,y)=>x*y>0n;
 const canonical=s=>{const flip=x=>[...x].map(t=>t==="X"?"Y":"X").join("");
 const rev=[...s].reverse().join("");return [s,rev,flip(s),flip(rev)].sort()[0];};
 return cases.map(({d,a,b,lo,hi,order,type})=>{
  const D=d.map(BigInt), A=BigInt(a),B=BigInt(b), E=D[3]-D[4],sgn=E>0n?1n:-1n;
  function w(z){
   const S=(A+B)*J+z,Q=(D[0]*A+D[1]*B)*J+D[2]*z,M=-Q+D[4]*S;
   return [E*A*J,E*B*J,E*z,M,-E*S-M].map(x=>sgn*x);
  }
  const L=w(BigInt(lo)),H=w(BigInt(hi));
  function q(x){return x.reduce((s,t,i)=>s+D[i]*t*t,0n);}
  if(q(L)*q(H)>=0n)throw Error("root not bracketed");
  for(let j=1;j<5;j++)if(!(L[order[j]]>L[order[j-1]]&&H[order[j]]>H[order[j-1]]))throw Error("order");
  for(const useGap of [false,true]){
   const f=[];
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
    const h=order[j],l=order[i];
    f.push(useGap?[L[h]-L[l],H[h]-H[l]]:[L[h]+L[l],H[h]+H[l]]);
   }
   for(let i=0;i<f.length;i++)for(let j=i+1;j<f.length;j++)
      if(!signs(f[i][0]-f[j][0],f[i][1]-f[j][1]))throw Error("contact at the limit");
  }
  if(canonical(order.map(i=>D[i]>0n?"YX":"XY").join(""))!==type)throw Error("cell");
  return {type,d,qLo:String(q(L)),qHi:String(q(H))};
 });
}
console.log(verifyNeutralLimit());
```

- [March weighted tournament roots](https://github.com/eliottcassidy2000/math/commit/57ce7aa6158083b86274b699dc8892f6d2eb837c) suggested using exact real root brackets instead of relying on an ambient real-rootedness guess.
- [August determinant-line and reduced-different audit](https://github.com/eliottcassidy2000/math/commit/dc127c9eac8ef90d8d73d3dfd4ccc0b4f03f7e08) suggested separating a missed component of the leading lattice condition from true failure of an integral lift. The compactness argument treats high valuation at bad primes without assuming good reduction.
- [November simultaneous dyadic and ternary core signatures](https://github.com/eliottcassidy2000/math/commit/bfb0496db68f016f6dc0cabf1efa7088dcf5d445) suggested carrying the same small-prime mark across both residual tests. Here one fixed \(M\) makes the near-boundary sieve uniform even when \(k\) is literally fixed, and the loss is controlled by \(\varphi(M)/M\), not \(1/M\) without normalization.
