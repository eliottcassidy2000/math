# Transverse elementary abelian gluing at every precision

Let G=(C_p)^d, A=Z_p[G], and B the normalization of A in Q_p[G]. At precision p^h the branch readings forget the ideal
```
K_h = (A ∩ p^h B)/p^h A.
```
The [level-one result](https://github.com/eliottcassidy2000/math/commit/1dc7bbbbb2d14581d6051c1651cf3179f1bfa0a8) says K_1 is the (p−1)-st power of the special-fiber augmentation ideal. The full filtration can also be made diagonal in the very same augmentation monomials.

For t_i=x_i−1, write t^α for 0≤α_i<p and set e=p−1, s_α=floor(|α|/e). **The normalized monomials p^(−s_α)t^α are a Z_p-basis of B.** Consequently:

- The branch-comparison Smith exponent attached to α is exactly s_α.
- The coefficient of t^α in A∩p^hB is divisible by p^max(0,h−s_α). The forgotten digit count is Σ_α min(h,s_α).
- Put I_h=A∩p^hB. Then **I_h I_j=I_(h+j)**. In particular the nilpotency index of K_h is exactly **1+ceil(d/h)** for h≥1. Increasing precision can reduce the nilpotence index even while the number of missing digits increases.

This is a transverse *elementary abelian* result. It does not apply to deeper individual axes C_(p^a), a>1, or restore multiplicative splitting or absolute Frobenius gluing.

## The branch-normalized monomial basis

The trivial branch of B is Z_p. Each projective line of F_p^d contributes a branch Z_p[ζ_p], with x_i read as ζ_p^(v_i) at a representative v. Let π=ζ_p−1. At that branch π has normalized valuation 1, p has valuation e, and p/π^e reduces to −1 by the cyclotomic equation. Also t_i=v_iπ+O(π²). Thus t^α has valuation at least |α| at every nontrivial branch and vanishes at the trivial one unless α=0. This proves integrality of each normalized monomial.

For linear independence mod p of these normalized monomials, suppose a combination uses coefficients c_α in Z_p, with at least one a unit. Discard terms with p-divisible coefficients. Among the remaining α choose the least residue r=|α|−e s_α (so 0≤r<e). At each nontrivial branch the coefficient at degree r in π is
```
F(v)=Σ_(α at this r) (−1)^s_α · c̄_α · v^α.
```
This is a nonzero polynomial with each individual degree below p. If it has a nonzero constant term then the trivial branch already detects the original combination. Otherwise F(0)=0 and F is nonzero at some nonzero v, by the elementary finite-field polynomial evaluation lemma. In this sum all degrees are r modulo p−1, so F(cv)=c^rF(v) for c∈F_p^×. Thus the branch representative on that line also detects the combination strictly below valuation e. No nontrivial linear relation modulo p is possible. The number of monomials equals rank_Zp B=p^d; therefore they are a basis. The unnormalized augmentation monomials form the familiar integral triangular basis of A. This proves the simultaneous coefficient and Smith assertions.

For example at p=3,d=3 the exponent multiplicities for s=0,1,2,3 are 4,13,9,1, from grouping the coefficients of (1+z+z²)^3 in bands of width p−1. The same counting applies for all p,d.

## Product filtration and exact nilpotence

In A, each monomial p^b t^α has total weight eb+|α|, and I_h consists of precisely the linear combinations of monomials whose weight is at least eh. Inclusion I_h I_j⊆I_(h+j) follows directly in the normalization. Conversely a generating monomial of weight at least e(h+j) can distribute its b copies of p into demands of sizes h,j measured in units of weight e, then fill remaining demands by distributing its |α| copies of the t_i of weight one. Assign any surplus to either factor. All exponent splits can be taken componentwise inside α, so there is no reduction of powers needed. This factors the monomial into members of I_h and I_j and proves the reverse inclusion.

It follows that the r-th ideal power of K_h is the image of I_(rh) in A/p^hA. Its exact base-p digit count is
```
Σ_α min(h, max(0, s_α−(r−1)h)).
```
The maximum s_α is d, attained by t_1^(p−1)…t_d^(p−1). Hence the power is nonzero exactly when (r−1)h<d. Explicitly r=ceil(d/h) factors can survive: partition the d axes into r nonempty groups of sizes ≤h and use one factor p^(h−s) times the product of t_i^(p−1) on each group of s axes. Their product is p^(rh−d) times the top monomial, nonzero modulo p^h. This simultaneously recovers the level-one index d+1 and the square-zero range h≥d. It distinguishes multiplicative behavior from the additive number of hidden digits, and is compatible with the [normalized trace duality](https://github.com/eliottcassidy2000/math/commit/762028bd646e76039467a76afa08597cf09f2438).

## Exact branch replay

The code evaluates every normalized monomial on every branch in the cyclotomic power basis, checks divisibility before reduction, and performs finite-field elimination on the normalized basis. It checks 27,034 branch coordinates across 13 choices of p,d.

```js
const digits=(p,d)=>Array.from({length:p**d},(_,n)=>Array.from({length:d},(_,i)=>Math.floor(n/p**i)%p));
function rank(M,p){
 const A=M.map(row=>row.slice());let h=0;
 for(let j=0;j<A.length;j++){
  let s=h;while(s<A.length&&!A[s][j])s++;if(s===A.length)continue;
  [A[h],A[s]]=[A[s],A[h]];let inv=1;while(inv*A[h][j]%p!==1)inv++;
  for(let i=h+1;i<A.length;i++)if(A[i][j]){
   const q=A[i][j]*inv%p;for(let l=j;l<A.length;l++)A[i][l]=(A[i][l]-q*A[h][l]+p*p)%p;
  }h++;
 }return h;
}
let checks=0,tab=[];
for(const [p,d] of [[2,1],[2,2],[2,3],[2,4],[2,5],[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[5,3],[7,2]]){
 const V=digits(p,d),projective=V.filter(v=>v.find(x=>x!==0)===1), rows=[],freq=Array(d+1).fill(0);
 for(const alpha of V){
  const h=Math.floor(alpha.reduce((a,b)=>a+b)/(p-1)),den=BigInt(p)**BigInt(h);
  freq[h]++;const coeff=[alpha.every(x=>!x)?1:0];
  for(const v of projective){
   let r=Array(p).fill(0n);r[0]=1n;
   for(let j=0;j<d;j++)for(let k=0;k<alpha[j];k++){
    const s=Array(p).fill(0n);
    r.forEach((a,i)=>{s[(i+v[j])%p]+=a;s[i]-=a;});r=s;
   }
   for(let i=0;i<p-1;i++){
    const x=r[i]-r[p-1];if(x%den)throw Error("not integral");
    coeff.push(Number((x/den%BigInt(p)+BigInt(p))%BigInt(p)));checks++;
   }
  }rows.push(coeff);
 }
 if(rank(rows,p)!==p**d)throw Error("normalized basis");
 tab.push([p,d,freq]);
}
console.log({checks,tab});
```
