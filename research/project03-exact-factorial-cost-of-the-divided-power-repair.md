# The exact factorial cost of repairing the fixed logarithmic frame

The [fixed-frame obstruction](https://github.com/eliottcassidy2000/math/blob/fa670c52d2f36f3f0c9d38833eb8d69e9deaf680/research/project03-infinite-marked-logarithmic-overlap-obstruction.md) shows that the unscaled tame and logarithmic integral power series overlap only in constants. Here is an integral replacement that keeps the same marked object, together with a sharp limit on how little it may rescale. It is a formal-group example, not a construction of an absolute shtuka.

Put T=exp(U)−1. For an integral series F(T)=Σ b_k T^k write F(exp(U)−1)=Σ a_n U^n and M_n=n!a_n. Let S(n,k) and s(n,k) be Stirling numbers of the second kind and signed first kind.

## One exact integral readout, not one arbitrarily chosen lift per prime

The two maps are

    M_n = Σ_{k≤n} k! S(n,k) b_k,
    k! b_k = Σ_{n≤k} s(k,n) M_n.

For the first, expand (exp(U)−1)^k by inclusion–exclusion and take the degree-n coefficient. For the second, expand log(1+T)^n/n! using (1+T)^x=exp(x log(1+T)) and compare coefficients of x^nT^k. Consequently an **integer** divided-power sequence (M_n) is the readout of an integral tame series if and only if, for every k,

    Σ_{n≤k} s(k,n) M_n ≡ 0 mod k!.

These congruences are triangular, so the same test works at finite depth and under restriction. Given a passing prefix, the next M_k has one forced residue mod k!, and conversely that residue always extends the prefix. Keeping just the integers M_n and dropping their triangular relation is not equivalent to the marked gluing.

## Every prime reads a different recurring grade, with an exact height price

For any prime p, let r∈{1,…,p−1} be the representative of a positive n mod p−1. Then

    M_n ≡ M_r mod p.

Indeed k! S(n,k)=Σ_{i=0}^k (−1)^(k−i) binom(k,i) i^n, and i^n≡i^r at every integer i, including multiples of p. This holds also for p=2, where r=1. At depth N the nonconstant mod-p readout thus has rank min(N,p−1): the first min(N,p−1) rows are triangular with nonzero diagonal k!.

Suppose j≥1 is the first nonzero nonconstant tame grade, and fix p>j with p∤b_j. For every n≡j mod p−1, the numerator M_n is a p-unit, since M_j=j!b_j. Hence the **exact** denominator valuation of a_n is

    −v_p(a_n) = v_p(n!) = (n−s_p(n))/(p−1),

where s_p(n) is the sum of the base-p digits. Higher marked grades cannot change this. For n with representative r<j the numerator is always zero mod p; when r>j its residue can be prescribed freely at that single n by changing b_r, since r! is a unit. This locates precisely the residue lane where the initial mark forces the full factorial toll.

The ordinary U-series therefore has p-adic radius of convergence exactly p^(−1/(p−1)) for every prime p>j not dividing b_j: M_n integral gives the lower bound, and the displayed infinite lane gives the matching upper bound. For the linear mark this includes every p-power grade at every p not dividing b_1. Thus replacing n! by a diagonal scale with uniformly smaller p-adic slope cannot repair a fixed nonzero mark. Conversely F(T)=T itself works in the factorial gauge with M_n=1 for all positive n.

## Arithmetic tensor operation in the repaired frame

Using divided powers U^[n]=U^n/n!, additive comultiplication reads

    Δ U^[n] = Σ_{i+j=n} U^[i]⊗U^[j].

In the same coordinate comparison it is multiplicative formal-group composition T⊕S=T+S+TS. Hence on integral tame series the tensor readout is the genuinely integral bivariate expression F(T+S+TS), not a reconstruction from two independent projections. Multiplication-by-m on the group reads U↦mU on the divided powers and T↦(1+T)^m−1 on the ordinary side. For m=p this reduces to T↦T^p mod p; these lifts commute because multiplication by m followed by k is multiplication by mk. This supplies a shared formal-group frame with compatible Frobenius lifts on that frame. It supplies neither a global geometric comparison category nor the required height/nonvanishing theorem for absolute shtukas.

## Exact replay

```js
function replay(){
const N=100, S=Array.from({length:N+1},()=>Array(N+1).fill(0n)), s=Array.from({length:N+1},()=>Array(N+1).fill(0n)), fac=[1n];
S[0][0]=s[0][0]=1n;for(let n=1;n<=N;n++){fac[n]=BigInt(n)*fac[n-1];for(let k=1;k<=n;k++){S[n][k]=S[n-1][k-1]+BigInt(k)*S[n-1][k];s[n][k]=s[n-1][k-1]-BigInt(n-1)*s[n-1][k];}}
let periods=0,inversions=0;for(const q of [2,3,5,7,11,13,17,19,23,29,31]){
 const p=BigInt(q);
 for(let n=1;n<=N;n++){
 const r=1+(n-1)%(q-1);
 for(let k=1;k<=N;k++){if((fac[k]*(S[n][k]-S[r][k]))%p)throw Error("residue");periods++;}
 }}
for(let seed=1;seed<=12;seed++){
 const b=Array.from({length:N+1},(_,i)=>BigInt((seed*i*i+7*i+seed)%53-26));
 const M=S.map(row=>row.reduce((t,v,i)=>t+v*fac[i]*b[i],0n));
 for(let k=0;k<=N;k++){if(s[k].reduce((t,v,i)=>t+v*M[i],0n)!==fac[k]*b[k])throw Error("inverse");inversions++;}
}
return {periods,inversions};}
console.log(replay());
```

The replay checks 110,000 individual Stirling periodicity congruences and 1,212 inverse-coordinate identities.
