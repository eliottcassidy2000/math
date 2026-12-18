# Exact S3-equivariant Witt first-tail rectification criterion

The [quinary equivariant shift](https://github.com/eliottcassidy2000/math/blob/d0cb61339345290039a893610a032ff20c2ac222/research/weil-witt-equivariant-tail-rectification-and-regular-escape-module.md) has a field- and exponent-dependent extension. For an odd prime p and the **same** exponent \(2\le e<p\) in all three source sectors, ask for one homogeneous degree-p head-only polynomial shift of each first tail that both linearizes the action of S3 and preserves **all three exact local valuations** on the two-digit carrier.

**Criterion.** For p≥5 this is possible exactly when \(e=2\), or \(e=3\) and \(p\equiv1\bmod3\). There is no solution at p=3. The solution set when nonempty is an affine space of explicitly counted dimension below. It does not impose the old named slot caps.

## From a carry equation to an existence criterion

Use heads x,y, first tails A,B, and u=x−y. The signed shear sends \((A,B)\) to \((A-B+C,-B)\); the swap exchanges them. Here \(C=(x^p-y^p-(x-y)^p)/p\), formed integrally before reduction. In each collapsing chart the head has order e and its first tail has order \((e-1)p\) by the [source valuation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/044fe39d1814ea6151dd117dcacbbbd2d04f08cb/sources/heraclitus-original-witt-local-jet-valuation-and-first-cancellation.md). Set
\[
 r=\lceil (e-1)p/e\rceil=p-\lceil p/e\rceil+1.
\]
Since \(e\nmid p\), the smallest head order which strictly exceeds the first tail's order is r. For shifted tails \((A+F,B+G)\), preserving all three valuations is equivalent to
\[
 F\in (x^r),\qquad G\in(y^r),\qquad F-G-C\in(u^r).
\]
Necessity follows from the value of the specific collapsing tail, since a smaller head term would dominate it with no cancellation. Sufficiency follows because the collapsing lead is unchanged; a spectator shift on the residue fiber is just translation by a head polynomial. The independent leading residues in a two-digit adapted chart therefore remain independent, hence recover the same valuation for *every* polynomial.

Such shifts (without equivariance yet) exist iff the degree-p carry class is zero in \(K[x,y]/(x^r,y^r,u^r)\). The [unequal-thickness carry pairing](https://github.com/eliottcassidy2000/math/blob/2b856e5ae384295e83a3492d656365d76772612e/research/witt-carry-loss-all-three-unequal-head-thicknesses.md) computes the rank of multiplication by the carry from degree zero in precisely that ring, after the sign substitution y→−y. That rank is zero iff \(3r\le2p+1\). Substituting r gives \(e=2\) for every odd p; \(e=3\) exactly for \(p\equiv1\bmod3\); and no \(e\ge4\).

For p≥5, average any such valuation-preserving shift over the six chart permutations. More precisely, if T is the shifted tail vector and \(\rho(g)\) is the desired linear head matrix, average the vectors \(\rho(g)^{-1}g(T)\) (with the consistent pullback convention). These are all still the old tail vector plus a homogeneous head shift satisfying the three affine divisibility conditions: the group only permutes the three named collapsing Witt directions up to sign. The average therefore stays in that affine space and transforms by \(\rho\). In p=3 one instead solves the two generator identities: \(F=a x^3+b x^2y\), \(G=F(y,x)\), and \(G(x-y,-y)=-G(x,y)\) forces \(b=0\). The remaining Frobenius terms cannot absorb the nonzero carry, as in the quinary source note. This is an obstruction only to the declared polynomial changes with heads held fixed.

At p=7,e=3 one may take \(F=4x^5y(x-y)\) and its swap G. The admissible shift is not obtained by assigning each carry monomial separately to one of the two coordinate axes: the third, diagonal, remainder is essential.

## Exact affine dimension

Differences of equivariant shifts are solutions of the homogeneous three divisibilities. Write \(H_d\) for binary forms of degree d with its ordinary chart action. Orient the three linear forms as \(x,-y,y-x\), which sum to zero. Each generator transposition permutes them with a common minus sign. The differences of shifts are therefore the kernel of the sum map from the three oriented line pieces \(\ell_i^r H_{p-r}\) to \(H_p\), on invariant components, with the common sign twist on source readings and target sum. The map without taking invariants is onto in the admissible range: the same truncated-box duality shows \(\dim(K[x,y]/(x^r,y^r,u^r))_p=(3r-2p-1)_+=0\). Averaging makes taking invariants exact because 6 is invertible.

The three pieces are transitive. On one piece the stabilizer reflection contributes a sign from the orientation and a sign to the r-th line power. Its invariants are thus the \((-1)^{r+1}\)-eigenspace in \(H_{p-r}\). Since on head coordinates a reflection has eigenvalues +1 and −1, the dimension of the affine solution space is
\[
 \#\{0\le j\le p-r:j\equiv r+1\pmod2\}
 \;-\;\#\{(i,j)\in\mathbb N^2:2i+3j=p-3\}.
\]
The second count is the dimension of sign semi-invariants in \(H_p\): a sign form is divisible by the product of the three reflecting linear forms, leaving an invariant. On the heads use \(x+y,x-2y,y-2x\), which are permuted and sum to zero; the invariant algebra is generated by their degree-two and degree-three elementary symmetric polynomials. The linear coordinate change has determinant a unit for p≥5. For admissible e=3 the affine dimension is exactly one, consisting of just the freedom to add the Frobenius pair, since \(p=6k+1,r=4k+1\) gives counts k+1 and k. For e=2 the two counts give floor((p−1)/4)−floor((p−3)/6)=floor(p/12)+1, since p≥5 is 1,5,7 or 11 mod 12.

The count concerns equivariant charts **preserving the valuations**. It does not price the original separate caps after the shift, compare different primes, or describe higher tails.

## Exact binary-polynomial replay

Solve the swap and signed-shear polynomial identities directly, with the divisibility restrictions. The script checks all allowed exponents at every prime p≤47, including the failure at three.
~~~js
const md=(x,p)=>(x%p+p)%p;
function bin(n,i){let v=1n;for(let j=1;j<=i;j++)v=v*BigInt(n+1-j)/BigInt(j);return v;}
function test(p,e){
 const r=Math.ceil((e-1)*p/e), I=Array.from({length:p-r+1},(_,i)=>r+i);
 const mod=x=>md(x,p), sign=n=>n%2?-1:1;
 const tcoef=(n,k)=>k<=n ? sign(p-k)*Number(bin(n,k)%BigInt(p)):0;
 const C=k=>k>0&&k<p?-sign(p-k)*Number((bin(p,k)/BigInt(p))%BigInt(p)):0;
 const M=[];
 for(let j=0;j<=p;j++){
  M.push(I.map(i=>mod(tcoef(p-i,j)+Number(j===p-i))).concat(0));
  M.push(I.map(i=>mod(tcoef(i,j)-Number(j===i)+Number(j===p-i))).concat(mod(-C(j))));
 }
 let R=0;
 for(let j=0;j<=I.length;j++){
  const k=M.findIndex((x,i)=>i>=R&&x[j]);if(k<0)continue;
  [M[R],M[k]]=[M[k],M[R]];
  let v=1;while(mod(v*M[R][j])!==1)v++;
  for(let i=R+1;i<M.length;i++){const c=mod(v*M[i][j]);for(let k=j;k<=I.length;k++)M[i][k]=mod(M[i][k]-c*M[R][k]);}
  if(j===I.length)return null;
  R++;
 }
 return I.length-R;
}
let checked=0,table=[];
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47]){
 const u=[];
 for(let e=2;e<p;e++){
  const r=Math.ceil((e-1)*p/e),v=test(p,e);
  const expected=p===3||3*r>2*p+1?null:
   Array.from({length:p-r+1},(_,j)=>j).filter(j=>(j-r-1)%2===0).length-
   Array.from({length:Math.floor((p-3)/3)+1},(_,j)=>j).filter(j=>(p-3-3*j)%2===0).length;
  if(v!==expected)throw Error(JSON.stringify({p,e,r,v,expected})); if(v!==null)u.push([e,v]);checked++;
 }table.push([p,u]);
}
console.log({checked,table});~~~
