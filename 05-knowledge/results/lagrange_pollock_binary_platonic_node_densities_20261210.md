# Binary noncube Pollock: every local density, including the lifted 29 seam

The [all-moduli pair theorem](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f) guarantees smooth coverage for the four noncube Platonic families, but it throws away the singular input classes. These classes contribute an **exact valuation law**: a linear staircase for split nodes and an even-valuation gate for nonsplit nodes. Together with the small-prime charts this gives the density at every prime for all ten unordered pairs (allowing repetition) and every positive integer target.

This unifies the parallel [tetrahedral/dodecahedral calculation](https://github.com/eliottcassidy2000/math/commit/04a1a54ac9c2e2c4b984ec1e93bb225dee1d64bc) and [29 splitting calculation](https://github.com/eliottcassidy2000/math/commit/5840542d28062e455ce10b6c29c287ad72daa2b8), and includes the other mixed pairs and the bad-prime icosahedral law. As in the [nested short-arc count](https://github.com/eliottcassidy2000/math/commit/bc6ea248c03063f658e4ed8d5afccc6c4b43fa85), retaining the full threshold profile rather than just the first cutoff is what recovers the extra mass.

In particular, for octahedral plus icosahedral numbers, the two nodes at target \(27\bmod29\) **separate one digit later**, into \(114\) and \(665\bmod841\). Consequently \(27\bmod29\) is a band of nearly doubled smooth density, but only two of its 29 subbands carry any additional singular mass.

## 1. Local counting formula

For \(T,O,I,D\) as in the pair theorem, write
\[
R_{p,k}(n)=p^k\Pr\bigl(F(X)+G(Y)\equiv n\bmod p^k\bigr)
\]
with independent Haar \(X,Y\in\mathbb Z_p\). This uses a probability over inputs, not a uniform distribution on the distinct image values. For \(p\ge5\), let \(S_p(n)\) be the number of smooth affine solutions modulo \(p\), computed for example by a convolution of input multiplicities and subtraction of the critical pairs. If \(p=5\) and one summand is \(I\), its polynomial is a bijective isometry (it is \(x\) modulo 5 with derivative 1), so \(R_{5,k}=1\).

In all other cases at \(p\ge5\) both cubics have unit leading and depressed linear coefficients. For each critical pair \((r,s)\) modulo \(p\) with output \(n\bmod p\), lift its two coordinates to roots of the corresponding derivatives in \(\mathbb Z_p\), using the same symbols for the lifts. Set
\[
\tau=F(r)+G(s),\quad e=v_p(n-\tau),\quad
\epsilon=\chi_p(-F''(r)G''(s)).
\]
Then for \(k\ge2\) the exact formula is
\[
R_{p,k}(n)=S_p(n)/p+\sum_{(r,s)}Q_{p,k}(e,\epsilon),
\]
where the table displays the contribution from a **single** node:
 
| Depth | Split (\(\epsilon=+1\)) | Nonsplit (\(\epsilon=-1\)) |
|---|---:|---:|
| \(e<2\) | \(0\) | \(0\) |
| \(2\le e<k\) | \((e-1)(1-1/p)\) | \(1+1/p\) for even \(e\); \(0\) for odd \(e\) |
| \(e\ge k\) | \(1+(k-2)(1-1/p)\) | \(1\) for even \(k\); \(1/p\) for odd \(k\) |

**Proof.** The smooth inputs lift with \(p^{k-1}\) extensions per pair. Around the lifted critical point of a cubic, write the difference as \(qU^2(1+bU)\) with \(q\) a unit and \(U\in p\mathbb Z_p\). The change \(U\mapsto U\sqrt{1+bU}\) is an isometry of this ball onto itself: the square roots are uniquely chosen congruent to 1, and their differences at \(U,U'\) are divisible by \(U-U'\); the linear unit factor therefore determines the distance. An isometry on this ball induces injections, hence bijections, at every finite level. See [Conrad's notes on Hensel's lemma](https://kconrad.math.uconn.edu/blurbs/gradnumthy/hensel.pdf) for the simple-root lift. The two coordinate changes leave a diagonal binary quadratic. After removing the factor \(p^2\), it is either a unit times a product of two independent Haar coordinates, or a unit times the norm from the unramified quadratic extension; the input-class mass \(p^{-2}\) cancels the density rescaling \(p^2\).

For a product at precision \(j=k-2\), a target of valuation \(t<j\) permits exactly \(t+1\) possible valuations of the first coordinate. Each contributes \(1-1/p\) to the normalized density by conditioning on its unit part. At the zero residue, the \(j\) valuations below \(j\) contribute \(j(1-1/p)\) and first coordinate divisible by \(p^j\) contributes 1. For the norm, a nonzero target has even valuation \(2a\), forcing both coordinates to be divisible by \(p^a\) and at least one not by \(p^{a+1}\). Removing their common power of \(p\) cancels the density rescaling. The norm is onto the units (surjective finite-field norm followed by smooth lifting); all unit targets have the same density by multiplication by a unit of specified norm. Their total input mass is \(1-p^{-2}\), hence density \(1+1/p\). The zero residue forces both coordinates to be divisible by \(p^{\lceil j/2\rceil}\). This proves every row.

## 2. Which primes can see a node?

Writing a depressed family as \(Ax^3+Lx+c\), the square of its critical value relative to \(c\) is \(u=-4L^3/(27A)\). For \(T,O,I,D\), the respective invariants \(L^3/A\) are
\[
-1/36,\quad 1/18,\quad 1/540,\quad -1/36;
\]
the constants are \(0,0,4/27,0\). Thus with \(N=n-c_F-c_G\), and \(u,v\) the two squared critical values, a necessary test for a singular input is
\[
(N^2-u-v)^2-4uv\equiv0\bmod p .
\]
The local rule uses actual rational residue roots, not all roots over an extension. This separates the exceptional-prime test from the split/nonsplit test.

Over \(\mathbb Q\), the critical fields are \(\mathbb Q(\sqrt3)\), \(\mathbb Q(\sqrt{-6})\), \(\mathbb Q(\sqrt{-5})\), and again \(\mathbb Q(\sqrt3)\). Each relative critical value is nonzero and irrational. Two values from distinct fields cannot add to a rational, because otherwise either value would belong to the intersection \(\mathbb Q\). Equal fields here mean equal invariants, so a rational sum requires opposite values, and the absolute sum is the sum of the constants, either 0 or \(8/27\). Hence for **positive integer targets** the prime test is a nonzero rational number and every exceptional cell has finite \(e\). The limit \(\lim_k R_{p,k}(n)\) exists and the middle row of the table gives its only possible nonzero singular contribution. The last row describes all finite-precision behavior, including exact critical targets in \(\mathbb Z_p\).

The tetrahedral/dodecahedral coincidence also holds on indices: \(D(m)=T(3m-2)\). This is a Haar-preserving reindexing at \(p\ne3\); it is not an equivalence of integer representation counts. In particular at \(p\ge5\) the \(TT,TD,DD\) local densities are identical.

## 3. The exceptional octahedral–icosahedral band

The difference of the octahedral and icosahedral invariants is \(29/540\). Differences involving the tetrahedral invariant are \(-1/12,-4/135\); at 5 the \(I\) map is already Haar. This explains why 29 is the only prime \(\ge5\) where two genuinely distinct nondegenerate shapes can give two nodes in one residue fiber.

For the \(O,I\) pair at 29, the original indices and the critical output digits are:
 
| \(O\) index mod 29 | \(I\) index mod 29 | \(\tau\bmod29\) | \(\tau\bmod841\) | \(S_{29}(\tau)\) |
|---:|---:|---:|---:|---:|
| 13 | 7 | 7 | 529 | 27 |
| 13 | 13 | 27 | 665 | 55 |
| 16 | 7 | 27 | 114 | 55 |
| 16 | 13 | 18 | 250 | 27 |

All four nodes split. The derivatives give the displayed input roots, one simple lift gives the second output digit, and the sign test is applied to \(O''(x)=4x\), \(I''(y)=15y-5\). The affine counts before deleting the nodes are \(28,57,57,28\), respectively, by the finite convolution in the replay. For the double-node class, the count also follows from its factorization as a line and a conic: they have \(29\) and \(30\) points with two shared points, and deleting those two nodes gives 55. This is the smooth reducible-fiber mechanism; the quadratic rule distinguishes actual lifted masses inside that fiber.

Therefore for \(n\equiv27\bmod29\) the limiting density is \(55/29\) unless \(n\equiv114\) or \(665\bmod841\). In the one matching subband it is
\[
\frac{55+28(v_{29}(n-\tau)-1)}{29}.
\]
There is no simultaneous growth at the two nodes at depth two or later. Intrinsically, choose square roots \(h_O,h_I\) of the squared critical values congruent modulo 29. They are units and \(v_{29}(h_O^2-h_I^2)=1\), so \(v_{29}(h_O-h_I)=1\); the competing critical targets differ by \(2(h_O-h_I)\), of valuation 1.

## 4. The small primes

At 2 the single-term laws from the pair theorem are Haar for \(O\), otherwise \((H+H_4)/2\), where \(H,H_4\) are normalized Haar on \(\mathbb Z_2,4\mathbb Z_2\). Thus the density is 1 with \(O\), otherwise \(3/4+\mathbf1_{4\mid n}\). At 3, \(T,O,D\) are Haar, so only \(I+I\) needs a correction.

Modulo 3 the two smooth \(I\) charts, indices 0 and 1, have outputs 0 and 1 respectively. Each is Haar on its output coset with total mass \(1/3\). The remaining chart, index 2, has output 0 and a unique \(3\)-adic critical point \(r\). In \(I(r+U)-I(r)\) the quadratic coefficient \((15r-5)/2\) is a unit. Hence the doubly critical chart is nonsplit (\(-1\) is nonsquare), and the same valuation rule works even though the depressed coordinates cannot be used at 3. The exact formula for \(k\ge2\) is
\[
R_{3,k}(n)=B(n\bmod3)+Q_{3,k}\bigl(v_3(n-2I(r)),-1\bigr),
\qquad (B(0),B(1),B(2))=(1,4/3,1/3).
\]
The base terms count all pairs where at least one chart is smooth: each eligible ordered pair contributes \(1/3\). In particular \(2I(r)\equiv6\bmod9\); no other residue modulo 9 can have a singular correction. Under a Haar-random target in \(\mathbb Z_3\), the four limiting densities \(1/3,1,4/3,7/3\) have masses \(1/3,1/4,1/3,1/12\), respectively: the exceptional mass is \(\sum_{a\ge1}(1-1/3)3^{-2a}=1/12\). At level one the four-family pair theorem already gives coverage. None of these statements is a claim about integer coverage by two summands.

## 5. Replay

Exact integer histograms (period \(6m\) is enough for each family). The reported check count includes 3-adic targets through \(3^6\). The panel reports the critical indices, three output digits and the affine counts before deleting nodes.

```js
const mod=(x,m)=>(x%m+m)%m, F=[
 [1,3,2,0,6],[2,0,1,0,3],[5,-5,2,0,2],[9,-9,2,0,2]
];
// Direct count uses exact BigInt integer-valued formulas; periods divide 6m.
function hist(j,m){const h=new Uint32Array(m), M=BigInt(m), [a,b,c,e,q]=F[j].map(BigInt);
 for(let x=0n;x<6n*M;x++)h[Number(((((a*x+b)*x+c)*x+e)/q)%M)]++;
 return h;
}
function Q(p,k,e,s){if(e<2)return 0;if(e>=k)return s?p+(k-2)*(p-1):(k%2===0?p:1);return s?(e-1)*(p-1):e%2===0?p+1:0;}
function v(x,p,k){let e=0;while(e<k && x%p===0){x/=p;e++;}return e;}
function reps(h,g,m,n){let R=0;for(let j=0;j<m;j++)R+=h[j]*g[mod(n-j,m)];return R/36;}
let checks=0, panel=[];
for(const p of [5,7,11,13,17,19,29,31])for(let k=2;k<=(p<=11?4:p===29?3:2);k++){
 const m=p**k, h=F.map((_,j)=>hist(j,m)), hp=F.map((_,j)=>hist(j,p)), sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 const der=(j,x)=>{let [a,b,c]=F[j];return (3*a*x+2*b)*x+c;}, 
 roots=F.map((_,j)=>Array.from({length:p},(_,x)=>x).filter(x=>mod(der(j,x),p)===0).map(r=>{let t=r;for(let s=p;s<m;s*=p){let a=0;while(a<p&&mod(der(j,t+s*a),s*p))a++;if(a===p)throw 'lift';t+=s*a;}return [r,t];}));
 for(let i=0;i<4;i++)for(let j=i;j<4;j++){
  const nodes=roots[i].flatMap(([r,t])=>roots[j].map(([w,z])=>{
   const val=(j,x)=>{const [a,b,c,e,q]=F[j].map(BigInt), X=BigInt(x);return Number(((((a*X+b)*X+c)*X+e)/q)%BigInt(m));};
   let T=mod(val(i,t)+val(j,z),m), ai=3*F[i][0]*r+F[i][1], aj=3*F[j][0]*w+F[j][1];
   return [T,sq.has(mod(-ai*aj*F[i][4]*F[j][4],p)),r,w];
  }));
  const targets=new Set([0,1,p-1,p,p+1,...nodes.flatMap(([t])=>[t,mod(t+p,m),mod(t+p*p,m),mod(t+p**3,m)])]);
  for(const n of targets){
   const hit=nodes.filter(([t])=>mod(t-n,p)===0);
   const rhs=reps(hp[i],hp[j],p,n)-hit.length+hit.reduce((a,[t,s])=>a+Q(p,k,v(n-t,p,k),s),0);
   const lhs=reps(h[i],h[j],m,n);if(lhs!==(m/p)*rhs)throw [p,k,i,j,n,lhs,rhs];checks++;
  }
  if(p===29 && k===3 && i===1 && j===2)panel=nodes.map(([t,s,r,w])=>[r,w,t%29,t%841,t,s,reps(hp[i],hp[j],p,t)]);
 }
}
for(let k=2;k<=6;k++){
 const m=3**k,h=hist(2,m), der=x=>15*x*x-10*x+2;let r=2;
 for(let s=3;s<m;s*=3){const a=[0,1,2].find(a=>mod(der(r+s*a),3*s)===0);r+=s*a;}
 const t=mod(r*(5*r*r-5*r+2),m);
 for(let n=0;n<m;n++){
  const rhs=[3,4,1][n%3]+Q(3,k,v(n-t,3,k),false);
  if(reps(h,h,m,n)!==(m/3)*rhs)throw [k,n,rhs,reps(h,h,m,n)];checks++;
 }
}
console.log({checks,panel});
```
