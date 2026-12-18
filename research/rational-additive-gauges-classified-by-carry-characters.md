# Rational additive gauges: exactly one carry class per cyclic factor

[Euler's prime-field projection test](https://github.com/eliottcassidy2000/math/blob/8c02561c25c968b96286c1621c36c77dcaf4393c/research/gilbreath-prime-field-additive-gauge-carry-obstruction.md) separates real factorization from rational descent and exhibits a radical. Here is a classification of **all** such radicals, not just that example, and a root-free rational evaluator when the interior fields cancel.

## Carry normal form for any finite abelian alphabet

Let the alphabet A be a finite abelian group and suppose a strictly positive rational bond B admits a real factorization
```
B(x,z) = U(x) V(z) H(z−x),     U(0)=V(0)=1.
```
Normalize in the usual unique way; uniqueness also follows from the fact that a positive real character of a finite group is trivial. Divide H by its rational constant H(0) when taking classes. Write T=R_(>0)^×/Q_(>0)^× additively. The three class functions in T satisfy, for d=z−x,
```
u(x)+v(x+d)+h(d)=0.
```
Taking d=0 gives v=−u, taking x=0 gives h=u, and the formula becomes u(x+d)=u(x)+u(d). Thus the entire rational obstruction is **one homomorphism A→T**. There are no independent row, column or difference obstructions once the real multiplicative test passes.

In a marked decomposition A=∏ C_(n_i), let e_i be the chosen generators and c_i=U(e_i)^(n_i), which is rational and positive. The class [c_i] mod positive rational n_i-th powers records u(e_i) exactly. Using standard residues [x_i] in 0,…,n_i−1, divide the row and increment factors by ∏ c_i^([x_i]/n_i) and divide the column factor by its inverse. What remains consists of positive rational functions U_0,V_0,H_0, and
```
B(x,z) = U_0(x)V_0(z)H_0(d) · product_i c_i^(([x_i]+[d_i]−[z_i])/n_i).
```
Every exponent here is zero or one: the original real radical occurs only through a **rational carry** when residues are added. Conversely every choice of carry classes occurs, by the displayed carry factors alone. Thus these classes completely classify passing bonds up to multiplication by rational row, column and increment functions. Rational splitting holds iff each class is trivial. Rebracketing three increments preserves the same total carry by telescoping the representative sums; associativity does not remove the class.

For F_p this means just **one** p-th-power test is required after Euler's real test. Compute c from the ratio of row products R_1/R_0. All other row classes are its indicated powers, the column classes are their negatives, and the increment classes are the same as the row classes. For the additive group of F_(p^d), at most d such p-th-power classes suffice in a chosen F_p basis.

## Cancellation along a chain and rational-only evaluation

At a shared vertex of two passing bonds the rationality of the product of normalized fields V_i(x)U_(i+1)(x) holds exactly when the two obstruction homomorphisms agree. This tests a whole marked vertex, not just the product of its field values. In particular, if all interior normalized fields cancel to one, every bond has the same class and hence one common rational representative c on F_p. Absorb rational gauge factors into the two ends and the varying rational increment weights H_i. For D≥1, the cooling condition on X is equivalent to Δ^(D−1)Y=0 for the increment word.

Evaluate the independent-increment Pascal recursion **over the formal rational algebra Q[T]/(T^p−c)**, giving increment y at bond i the weight H_i(y)T^[y]. No actual root or cyclotomic number needs to be chosen. Its result is Σ_(r=0)^(p−1) Q_r T^r; Q_r collects precisely the products of rational weights times c to the number of cumulative increment carries. With initial state x and endpoint z=x+r mod p, the two endpoint fields contribute the remaining rational factor
```
 A(x) U_0(x) V_0(z) c^floor(([x]+r)/p).
```
Sum it against Q_r over r and x. Indeed the total exponent of the would-be radical is [x]+sum[y]−[z], divisible by p, and the algebra records its quotient exactly. This costs O_p(L) rational operations by the [independent prime-field Pascal recursion](gilbreath-additive-markov-cooling-all-folds-linear.md), with degree-p arrays and rational multiplications only. It explains why coherent transport can have a genuinely nontrivial local descent class while the full chain's evaluation remains rational. Nothing here constructs arithmetic Frobenius or estimates actual prime gaps.

### Replay

Check the quotient-ring accumulation and rational endpoint rule against direct enumeration for alphabets 2, 3 and 5, variable bond increments and arbitrary positive endpoint weights. The fast Pascal recursion over a commutative coefficient algebra uses only addition and multiplication, already established in the cited note.
```js
function tuples(n,p,fn,a=[]){if(a.length===n){fn(a);return;}for(let j=0;j<p;j++)tuples(n,p,fn,[...a,j]);}
function zero(a,k,p){for(let j=0;j<k;j++)a=a.slice(1).map((x,i)=>(x-a[i]+p)%p);return a.every(x=>!x);}
for(const p of [2,3,5])for(let L=2;L<=6;L++)for(let k=1;k<L;k++){
 const c=2n,h=(i,d)=>BigInt(1+(2*i+d)%4),U=x=>BigInt(1+x),V=x=>BigInt(1+x*x),A=x=>BigInt(1+2*x);
 let ref=0n;
 tuples(L,p,x=>{
  if(!zero(x,k,p))return;
  let w=A(x[0])*U(x[0])*V(x.at(-1));
  for(let j=0;j<L-1;j++)w*=h(j,(x[j+1]-x[j]+p)%p)*(x[j+1]<x[j]?c:1n);
  ref+=w;
 });
 const Q=Array(p).fill(0n);
 tuples(L-1,p,y=>{
  if(!zero(y,k-1,p))return;
  const s=y.reduce((a,b)=>a+b,0);
  Q[s%p]+=y.reduce((w,d,i)=>w*h(i,d),c**BigInt(Math.floor(s/p)));
 });
 let got=0n;for(let x=0;x<p;x++)for(let r=0;r<p;r++)
   got+=A(x)*U(x)*V((x+r)%p)*(x+r>=p?c:1n)*Q[r];
 if(got!==ref)throw Error([p,L,k]);
}
```
