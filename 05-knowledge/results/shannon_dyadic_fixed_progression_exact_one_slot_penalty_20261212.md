# One extra slot is the exact fixed progression penalty at dyadic cutoffs

December 12, 2026. The [fixed-tag rigidity](https://github.com/eliottcassidy2000/math/commit/5ce84d61aaac1aab026a5eacaa70a60d9a212ef5) rules out attaining the slope \(3k^2\) with fixed tags for core cutoff \(P=4k\), \(k>1\). [Euler's quantitative bound](https://github.com/eliottcassidy2000/math/commit/a3785e014e0deaab90ed334aa64765dfdaf2f34b) and [Cauchy's refinement](https://github.com/eliottcassidy2000/math/commit/b004e97beab339eb66a5ddb18004617ef7ec6c23) quantify the loss as a function of tag size. This note determines the exact integer step when the square-zero offsets are required to form one arithmetic progression.

**Theorem.** For every even \(k\ge2\), in particular every dyadic \(P=4k\ge8\), the least possible fixed positive integer step is
\[
q=3k^2+1.
\]
The two short tags can be fixed with absolute values at most \(5k\), and the target cutoff can be taken to be \(D(qr+O(k^2))\), with an absolute implied constant. Here \(D\) is a multiple of \(P\), and \(r\) is the square-zero population. Arbitrary periodic patterns of several progression cosets can have noninteger slope below \(q\); this does not claim a fixed-tag gap of one for such patterns.

## Lattice with determinant one above the hexagon area

The half-height address triangle is \(T_{2k-1}=\{(x,y)\ge0:x+y\le2k-1\}\). Its difference set is the integer ball of radius \(2k-1\) for \(\|v\|=\max(|v_x|,|v_y|,|v_x+v_y|)\). The moment that matters is not the triangle cardinality but this difference set; compare the hexagonal anticodes of [Etzion, Schwartz and Vardy](https://arxiv.org/abs/math/0406246).

Use the lattice \(\Lambda\) with basis
\[
 u=(2k,1-k),\qquad v=(k-1,k+1).
\]
It has determinant \(q=3k^2+1\) and minimum norm \(2k\). To see the lower bound, suppose a lattice vector has norm at most \(2k-1\). Each coordinate in the inverse basis then has numerator of absolute value at most \(2k(2k-1)<2q\); evaluate each inverse linear form on the six vertices of the unit hexagon. The two integer coefficients are in \(\{-1,0,1\}\). The eight nonzero combinations are signs of \(u,v,u+v,u-v\), and their norms are at least \(2k\).

To protect the **full** core triangle \(T_{4k-1}\) while keeping the tags small, use a primitive kernel vector \(w\) chosen from
\[
2u+v=(5k-1,3-k),\qquad u+2v=(4k-2,k+3).
\]
Their coordinate gcds divide 14. With \(k\) even the gcds are odd; the first can share a factor of 7 only at \(k\equiv3\bmod7\), the second only at \(k\equiv4\bmod7\). At least one is primitive, and both have norm greater than \(4k-1\). Take the integer map \(\phi(x,y)=w_y x-w_x y\). It is injective on the full core triangle over the integers, since its primitive kernel generator is too long to be a difference. Modulo \(q\) it vanishes on \(\Lambda\) by determinants and is surjective by primitivity, so its kernel modulo \(q\) is exactly \(\Lambda\). The half-height triangle is therefore injective modulo \(q\).

## Lift and optimality

Take the square-zero tag centers \(c,c+q,\ldots,c+(r-1)q\). Choose \(c=O(k^2)\) positive so the translated half-height addresses lie strictly above the full core tags. Distinct triangle addresses have distinct residues modulo \(q\); a fixed address occupies a different integer at each center. Thus there are no collisions.

For signed short tags \(a,b\), fix \(E=P\max(0,-a,-b)\). Choose \(L=qr+O(k^2)\) so all short-address tags (both core and translated) lie in an interval of width \(<L\), and their maximum is \(<L-E\); this is possible because \(|a|,|b|\le5k\). Send the long generator to \(u^L\), the two short generators to \(u^{DL/P+a},u^{DL/P+b}\), and the square-zero generators to \(u^{DL/2+c+jq}\), in the ring cut off at \(N=DL-E\). Each generator has order at least \(N\) divided by its cutoff, so all forbidden words vanish. All visible words survive; their tag span keeps distinct integer-weight blocks disjoint. The target is \(D(qr+O(k^2))\), uniformly for \(P\mid D\).

For the lower bound, an arithmetic progression of step \(q'\) with fixed tags for unbounded populations requires distinct half-height residues modulo \(q'\); any collided pair would differ by an integer multiple of \(q'\) and conflict once the progression is long enough. The \(3k^2\)-site shadow has all its differences in the half-height difference set, so its residues must also be distinct. Hence \(q'\ge3k^2\). Equality would yield slope \(3k^2\) at fixed tags, contrary to the hexagon rigidity theorem. Since \(q'\) is an integer, the next value is precisely the construction above.

For example, at \(P=8\) the signed tags \((1,-9)\) work with step 13. The unrestricted slope allowing larger banks of starts is 12; it is the exact *one-progression* price that is 13.

## Replay

The following integer replay checks both levels of injectivity and the actual progression pack for 50 cutoffs, in 5,528,280 address checks.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const norm=(x,y)=>Math.max(Math.abs(x),Math.abs(y),Math.abs(x+y));
const f=(x,q)=>(x%q+q)%q;
let checks=0;
for(let k=2;k<=100;k+=2){
 const q=3*k*k+1;
 let x=5*k-1,y=3-k;
 if(gcd(x,y)!==1){x=4*k-2;y=k+3;}
 if(gcd(x,y)!==1||norm(x,y)<4*k)throw Error('primitive core');
 const a=y,b=-x,S=new Set(),T=new Set();
 for(let i=0;i<4*k;i++)for(let j=0;i+j<4*k;j++){
  const z=a*i+b*j;if(S.has(z))throw Error('core');S.add(z);checks++;
  if(i+j<2*k){const t=f(z,q);if(T.has(t))throw Error('half');T.add(t);}
 }
 const min=Math.min(0,(4*k-1)*a,(4*k-1)*b),max=Math.max(0,(4*k-1)*a,(4*k-1)*b);
 const c=1+max-min,W=new Set(S);
 for(let z=0;z<Math.min(k,12);z++)for(let i=0;i<2*k;i++)for(let j=0;i+j<2*k;j++){
   const u=c+q*z+a*i+b*j;if(W.has(u))throw Error('packing');W.add(u);checks++;
 }
}
console.log({checks,cutoffs:50});
```
