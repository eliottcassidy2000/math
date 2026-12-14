# Exact binary quadratic chart-obstruction polynomial

Let r=2^h and let K=F_(r^d) for a nontrivial power of two d. A bank is a subset of P¹(K). Its projective class is *obstructed* if fixed by σ:x↦x^r but no projectively equivalent bank is fixed by σ.

**Constant fiber theorem.** Take b∈K of relative trace 1 and u(x)=x^r+b, with u(∞)=∞. Every obstructed class contains precisely r different u-invariant banks. For r=2 this recovers the two-chart quotient of the [full square-Frobenius tower](https://github.com/eliottcassidy2000/math/blob/921b629fb68b5eddf6bb1f6f1be1f09ef4cd7162/research/projective_frobenius_nonsplit_binary_tower_exact_profile_20261214.md), but the relative trace of the bank's translation subgroup need not vanish when r>2.

**Exact quadratic count.** Now set d=2, let n=r²/4, e=h−1, and define w₀=1 and
\[
 w_j=1-\sum_{i<j}2^{j-i}{j\brack i}_2w_i,
\]
where the bracket is the number of i-dimensional subspaces in F₂^j. Put \(f=r/2,\ t_j=(n/2^j-f)/2\). The polynomial whose coefficient at \(X^k\) counts obstructed classes at **each** of sizes \(4k\) and \(4k+1\) is
\[
  \frac{1}{r}\left[(1+X)^n-\sum_{j=0}^{e}2^{e-j}{e\brack j}_2\, w_j
    (1+X^{2^j})^{f}(1+X^{2^{j+1}})^{t_j}\right].
\]
There are no obstructed classes at the other sizes. In particular sizes 8 and 9 each have **exactly \(r^2(r-2)/32\)**, sharpening the [two-cycle asymptotic](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md). Over F₆₄, the first seven positive coefficients, for \(k=2,\dots,8\), are 12, 56, 206, 504, 952, 1360, 1542, with reflection \(k\mapsto16-k\).

## 1. The trace register and the constant fiber

A stable class admits a σ-fixed chart exactly when a lift of σ of order d stabilizes the bank. This is the finite-field descent criterion: a semilinear projective lift with trivial d-th power is conjugate to σ. One can scale its matrix by a factor of prescribed relative norm to get a trivial matrix product, then apply linear Galois descent; see the [primary semilinear descent treatment](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0017089500020164). The trace difference \(N(x)=x^r-x\) has image the trace-zero hyperplane (kernel F_r, and the trace telescopes on N). Relative trace is nonzero since its polynomial degree is less than \(|K|\).

Any lift whose d-th power has odd order can be powered down inside its coset to a lift of order d (take an exponent divisible by that odd order and congruent to one mod d). In characteristic two an even-order projectivity is a unipotent involution: a matrix with two distinct eigenvalues has odd projective order, while a nontrivial Jordan block squares to a scalar. Thus a lift of an obstructed class has d-th power a translation after normalizing its unique fixed point to ∞. With this point fixed, the lift is \(ax^r+c\). Its multiplier norm is 1 (the d-th power is a translation), so scaling the coordinate removes a, by cyclicity of \(K^\times\). The d-th iterate is then translation by the nonzero relative trace of c. Scaling by an element of F_r normalizes that trace to 1, and a translation brings the lift to u. The latter has d-th power \(x+1\); it acts in cycles of length 2d on the affine points. Its only fixed point is ∞.

For a normalized bank S define its translation group \(L=\{\ell:S+\ell=S\}\) and \(T=\operatorname{Tr}_{K/F_r}(L)\), both F₂-spaces. We have \(1\in L\). Take a Sylow 2-subgroup P containing u in the stabilizer of S inside the semilinear group with field powers from σ. As the projective line has odd cardinality, P has a fixed point, necessarily ∞. In the affine group quotient by translations, P projects injectively to the field group (the multiplier group is odd) and contains the image of u. Thus in P all multipliers are 1. Moreover every translation in L belongs to P: the full translation subgroup of the affine semilinear stabilizer is normal there, so its product with P is a 2-subgroup. Consequently the lifts of σ in P are \(x^r+b+\ell\) with \(\ell\in L\). Sylow conjugacy does not change the field exponent. Such a lift has order d exactly if \(\operatorname{Tr}(\ell)=1\). Hence the normalized bank is obstructed **if and only if \(1\notin T\)**.

Now, if g carries S to another normalized bank S′, conjugate \(gug^{-1}\) into a Sylow 2-subgroup of the latter's semilinear stabilizer containing u. The conjugator can be chosen projective by multiplying it on the left by a power of u to kill its field exponent. The resulting transporter g′ must preserve ∞ (the nontrivial d-th powers are translations) and be affine of slope \(c\in F_r^\times\) (its conjugated lift has multiplier 1). So all normalized equivalences can be realized inside \(M=K^+\rtimes F_r^\times\).

For \(g(x)=cx+a\) in M, the condition for gS to be normalized is that \(g^{-1}ug\) preserve S, namely
\[
 c^{-1}\bigl(N(a)+b\bigr)-b\in L.
\]
Taking trace shows that \(c^{-1}-1\in T\). If \(1\notin T\), exactly \(|T|\) slopes qualify, and for each of them there are \(r|L|/|T|\) shifts a by the trace difference count. There are \(r|L|\) good transporters altogether. Their fibers over normalized banks have order \(|\operatorname{Stab}_M(S)|=|L|v\), with \(v\) an odd divisor of \(r-1\). Thus the number of banks is \(r/v\), an integer, forcing \(v=1\). This proves the constant r and also shows why dividing the translated-return envelope by r is exact **after** removing the split banks. This is not a count of σ-fixed charts in the original field; obstructed classes have none of those.

## 2. Count the split exceptions by intersecting periods

For d=2, u has n cycles of length 4 and the optional point ∞. Work in the affine space \(E=\operatorname{Tr}^{-1}(1)/\langle1\rangle_{\mathbb F_2}\), of dimension e. The translation-period points of E for a normalized bank form either the empty set or an affine subspace. Thus a bank is split exactly when this subspace is nonempty.

For an affine j-flat A of E to be contained in the period points, S must be invariant under the additive span W of its lifted points and 1. W has dimension j+2 over F₂ and trace image F₂. Also \(N(W)\subseteq\langle1\rangle\) because for d=2, \(N=\operatorname{Tr}\). So W is σ-invariant. On \(K/W\), u is an involution, since \(u^2=T_1\). Its fixed cosets satisfy \(N(x)+b\in W\): there are \(2^{j+1}\) possible elements of trace 1 in W, \(r\) points x per element, and \(2^{j+2}\) points per coset. It therefore has exactly f fixed cosets at every j. The rest are \(t_j\) pairs. A fixed coset consumes \(2^j\) whole four-cycles' worth of points and a coset pair consumes \(2^{j+1}\), giving the product in the formula.

There are \(2^{e-j}{e\brack j}_2\) affine j-flats in E. The defining recurrence for \(w_j\) means that the sum of weights over all flats inside any nonempty affine l-flat is exactly 1; over an empty period set it is 0. Therefore the weighted polynomial counts each split bank once, even when it has many different trace-one periods. Subtract from the full cycle polynomial, divide by the constant fiber r, and treat the optional ∞ separately. For \(k=2\) the j=0 and j=1 terms cancel the contributions from choosing two fixed cosets; the remaining split count is \(r^2(r-2)/16\) normalized banks. Subtraction and division yield the claimed exact coefficient. A single selected four-cycle always splits.

The required weight correction is an instance of the [archived tournament perspective lesson](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md#tournaments-and-recursive-information): counts of marked witnesses need not be counts of unmarked objects. Here the whole affine geometry of possible witness periods, not just the existence of one visible return, gives the exact correction. The result does not change the separate five-phase threshold or settle an open conjecture.

## Replay

This evaluates the polynomial in integer arithmetic and independently enumerates every normalized finite bank over F₄, F₁₆, and F₆₄ using pointwise tests for the trace-one translation periods. Over F₂₅₆ it prints the first eight exact coefficients without enumerating banks. Field polynomials in the replay are packed in the usual binary coefficient convention.

```js
function brute(r,poly){
 const Q=r*r;
 function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&Q)a^=poly;}return c;}
 function pow(a,n){let y=1;for(;n;n>>=1,a=mul(a,a))if(n&1)y=mul(y,a);return y;}
 const V=[...Array(Q).keys()],tr=x=>pow(x,r)^x,b=V.find(x=>tr(x)===1),u=x=>pow(x,r)^b;
 const cycles=[],seen=new Set();for(let x of V)if(!seen.has(x)){let C=[],y=x;do{C.push(y);seen.add(y);y=u(y);}while(y!==x);cycles.push(C);}
 const n=cycles.length,full=(1<<n)-1, id=new Map();cycles.forEach((C,i)=>C.forEach(x=>id.set(x,i)));
 const out=Array(n+1).fill(0);
 for(let m=0;m<=full;m++){
  let split=V.some(d=>tr(d)===1&&V.every(x=>((m>>id.get(x))&1)===((m>>id.get(x^d))&1)));
  if(!split)out[cycles.filter((_,j)=>m>>j&1).length]++;
 }
 return out.map(a=>a/r);
}
function bin(n,k){if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;}
function gb(n,k){if(k<0||k>n)return 0n;if(k===0)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k);}
function exact(r){
 const n=r*r/4,e=Math.log2(r)-1,w=[];
 for(let j=0;j<=e;j++){w[j]=1n;for(let i=0;i<j;i++)w[j]-=(1n<<BigInt(j-i))*gb(j,i)*w[i];}
 return Array.from({length:n+1},(_,k)=>{
  let s=0n;
  for(let j=0;j<=e;j++){
   const step=2**j,f=r/2,t=(n/step-f)/2;
   if(k%step)continue;
   let C=0n;for(let h=0;h<=t;h++)C+=bin(t,h)*bin(f,k/step-2*h);
   s+=(1n<<BigInt(e-j))*gb(e,j)*w[j]*C;
  }
  let x=bin(n,k)-s;if(x%BigInt(r))throw Error("division");return x/BigInt(r);
 });
}
for(let [r,p] of [[2,7],[4,19],[8,67]]){
 const a=brute(r,p), b=exact(r).map(Number);
 if(String(a)!==String(b))throw Error("Mismatch");
 console.log(r,b);
}
console.log(16,exact(16).slice(0,8).map(String));
```
