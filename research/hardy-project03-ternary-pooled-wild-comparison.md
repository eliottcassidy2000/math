# A ternary pair of Project 03 comparisons fills the missing output lattice

The [individual normalized wild comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/230cbdeb509f282a932839e877cf9bedd793cb44/research/project03-normalized-wild-jet-difference-smith.md) has diagonal charges j=1,…,N−1 after removing a common scalar. A new distinction appears when combining comparisons: pooling their **output images** (independent input registers) is not the same as stacking their reads on **one shared input**. In residue characteristic three, two suitable pooled comparisons fill all missing directions. No such pooled family fills them in the first reduction for p≥5, if there were missing directions to begin with.

## Normalize and keep the same marked output

Let Z=log(1+T), f_d=(exp(dZ)−1)/d, and B_d send named grade j to f_d^j, truncated at N. Use wild d,e∈pℤ_p and distinct d,e. In output degrees 2,…,N, divide the comparison by λ=(d−e)/2. Write A_(d,e)=(B_d−B_e)/λ there, with only nontrivial input grades 1,…,N−1. From the individual proof,
```
A_(d,e) = U_(d,e) · diag(1,2,…,N−1)
```
with U integral and unit lower triangular. Identify input label j with output degree j+1 after factoring out this diagonal.

For odd p, f_e/Z≡1 mod the maximal ideal. The column-specific correction from the binomial expansion of f_d^j−f_e^j is 1 modulo the maximal ideal, since v_p(λ)≥1 and (k−1)−v_p(k)≥1 for k≥2. Therefore U modulo that ideal is multiplication by (f_d−f_e)/(λZ²). Its coefficient in degree n−2, n≥2, has valuation at least n−2−v_p(n!). Besides n=2, the only possible equality at an odd prime is n=3,p=3, by v_p(n!)≤(n−1)/(p−1) (and a direct n=4 check). Consequently the common output forms are
```
p≥5:  U = I   (mod maximal ideal).
p=3:  U = I + c S   (mod maximal ideal), c=(d+e)/3 mod 3.
```
Here S sends output label j to j+1 and drops the top label when it shifts off the end. This description retains the low mark that individual Smith exponents forget.

## Output span, output intersection, and shared-input stack

Put n=N−1 and let V be the span of output labels j with p not dividing j. For p≥5 all images reduce to V, so no number of normalized comparisons fills the missing first-layer directions. For p=3 a single image reduces to (I+cS)V. If c differs for two comparisons, the sum contains V and SV by subtraction. Every missing label 3i is the shift of the live label 3i−1, so the sum is all residue output directions. Nakayama's lemma makes this **an exact integral spanning result**, not just a rank count. If both have the same unnormalized scalar valuation, their unnormalized sum is the corresponding scalar multiple of the full lattice.

For the same two normalized images L₁,L₂ the quotient by their intersection is, in fact,
```
R^n / (L₁ ∩ L₂) ≅ (R^n/L₁) ⊕ (R^n/L₂)
```
because L₁+L₂=R^n. The intersection remembers two copies of the individual factorial torsion, even while the pooled sum has none. Conversely, stacking any number of normalized comparisons on one input has exactly the individual Smith exponents: each block has the same right diagonal, and multiplication by U_i followed by its inverse changes only that block's output. A stack of unnormalized comparisons likewise has the Smith profile of the comparison with smallest v_R(λ), since the others can be subtracted using integral ratios.

At p=3 take common baseline e=9 and other strides d=3,6. The slopes are 1 and 2, and both λ have valuation one. At N=10 each normalized comparison has first-layer rank six. Pooling gives **nine** while stacking gives **six**; the quotient by the intersection has exponents 1,1,1,1,2,2 in p-digits (discarding zero exponents). This is a marked local analogue of the [shared-middle versus independent tensor reads](https://github.com/eliottcassidy2000/math/commit/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a), not a cross-prime Frobenius construction. The initial binary layer τ=0 remains out of scope.

## Reproducible checks

Use exact Stirling coefficients before reduction, test 1200 normalized column profiles, and compare pooled and stacked ranks at p=3 and 5.

```js

const K=26,F=[1n],S=Array.from({length:K+1},()=>Array(K+1).fill(0n));S[0][0]=1n;
for(let n=1;n<=K;n++){F[n]=F[n-1]*BigInt(n);for(let j=1;j<=n;j++)S[n][j]=S[n-1][j-1]+BigInt(j)*S[n-1][j]}
function residue(a,b,p){if(!a)return 0;while(b%p===0n){if(a%p)throw Error('not integral');a/=p;b/=p}for(let j=0n;j<p;j++)if((b*j-a)%p===0n)return Number(j);throw Error();}
function M(p,d,e,N,divideJ=false){
 p=BigInt(p);d=BigInt(d);e=BigInt(e);
 return Array.from({length:N-1},(_,i)=>Array.from({length:N-1},(_,k)=>{
 const n=i+2,j=k+1;
 if(n<=j)return 0;
 return residue(2n*F[j]*S[n][j]*(d**BigInt(n-j)-e**BigInt(n-j)),
  F[n]*(d-e)*(divideJ?BigInt(j):1n),p);
 }));
}
function rank(B,p){
 const A=B.map(x=>x.slice()),w=A[0].length;let n=0;
 for(let j=0;j<w;j++){
 const i=A.findIndex((r,i)=>i>=n&&r[j]);if(i<0)continue;
 [A[i],A[n]]=[A[n],A[i]];
 const inv=Array.from({length:p},(_,k)=>k).find(k=>A[n][j]*k%p===1);
 for(let h=n+1;h<A.length;h++){
  const t=A[h][j]*inv%p;
  for(let k=j;k<w;k++)A[h][k]=(A[h][k]-t*A[n][k]+p*p)%p;
 }n++;
 }return n;
}
let cases=0;
for(let p of [3,5,7,11])for(let N=2;N<=26;N++)for(let d of [0,p,2*p,p*p])for(let e of [0,p,2*p,p*p]){
 if(d===e)continue;
 const A=M(p,d,e,N,true),c=p===3?(d+e)/3%3:0;
 for(let i=0;i<N-1;i++)for(let j=0;j<N-1;j++)
 if(A[i][j]!==+(i===j)+c*+(i===j+1))throw Error('shape');
 cases++;
}
function combined(p,d,e,f,N){
 const A=M(p,d,f,N),B=M(p,e,f,N);
 return [rank(A,p),rank(B,p),rank(A.map((r,i)=>[...r,...B[i]]),p),rank([...A,...B],p)];
}
for(let N=2;N<=26;N++){
 const n=N-1,t=n-Math.floor(n/3),u=n-Math.floor(n/5);
 if(String(combined(3,3,6,9,N))!==String([t,t,n,t]))throw Error('ternary');
 if(String(combined(5,5,10,25,N))!==String([u,u,u,u]))throw Error('odd five');
}

if(cases!==1200||String(combined(3,3,6,9,10))!=='6,6,9,6')throw Error('replay');
console.log({cases,example:combined(3,3,6,9,10)});
```
