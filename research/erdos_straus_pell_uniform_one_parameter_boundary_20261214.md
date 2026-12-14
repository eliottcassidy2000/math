# Every inverse Pell level has just one uncertain boundary parameter

The [reverse-Pell classification](https://github.com/eliottcassidy2000/math/blob/c5cd1f11f61976690ffe96e958d16a29a2f56cbd/research/erdos_straus_all_double_rows_pell_ladder_erdos_20261214.md), [valid from numerator 2](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md), counts each parameter w with weight τ(w). The [exact cubic subtraction](https://github.com/eliottcassidy2000/math/blob/43dc90d37c6496d0f020073fd9f0227c67cbb389/research/erdos_straus_pell_fiber_divisor_summatory_and_haar_tail_20261214.md) separates the first two levels. Here we remove **every** level's row polynomial from the aggregate except for one boundary test per level.

Let N=m²w, (A₀,B₀)=(1,1), and use the [positive frieze transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/0094ff1ef3f193b9f565ee9098ecd18ef185ec11/concepts/divisor-symmetry-unit-quotient/reverse-pell-collision-branches.md) (A′,B′)=(A+NB,A+(N+1)B). The selected row is Yᵣ(w)=mwAᵣBᵣ. Write Xᵣ=(K/m^(4r+1))^(1/(2r+1)) and Wᵣ=floor(Xᵣ).

For any real w>0 the two polynomials Aᵣ,Bᵣ lie between Nʳ and (N+2)ʳ, by induction on the two positive row sums of the transfer. Therefore for every r≥1,
```
m^(4r+1) w^(2r+1) ≤ Yᵣ(w) < m^(4r+1) (w+2/m²)^(2r+1).
```
Since 2/m²≤1/2, all positive parameters below Wᵣ pass and all those above Wᵣ fail. **Only Wᵣ itself needs evaluation.**

Let D(n)=sum_{w≤n} τ(w). If Cₘ(K) is the number of nonbase doubled row–residue classes, the exact formula is
```
Cₘ(K) = sum over r≥1 with Wᵣ≥1 of
        [ D(Wᵣ) − τ(Wᵣ)·[Yᵣ(Wᵣ)>K] ].
```
This needs at most logarithmically many Pell boundary tests, plus ordinary divisor summations; it does not claim logarithmic running time for those summations. In particular Cₘ(K)=sum D(Wᵣ)+O_ε(K^ε) for every ε>0, uniformly in m≥2: there are at most O(log(2K)) terms, and the standard subpower bound for τ absorbs the logarithm. Keeping D rather than replacing it with its smooth approximation preserves the small higher levels without losing them in divisor-count fluctuations.

The shift **2/m²** is optimal as a bound uniform in r and w for this monomial sandwich. The coefficients of N^(r−1) in Aᵣ and Bᵣ are 2r−1 and 2r, by the same transfer. For each fixed r, the effective shift as w grows tends to (4r−1)/(m²(2r+1)), which tends to 2/m² as r increases. This sharpness is about the continuous row sandwich, not the count of integer boundary failures.

This classifies and counts possible double classes. It does not force a first Type II witness for any prescribed prime.

## Exact integer replay

The replay checks 173,250 windows on and immediately around power and Pell endpoints, including endpoints large enough to require BigInt.

```js
function cut(m,k,K){
 const p=BigInt(2*k+1),c=m**BigInt(4*k+1);
 let lo=0n,hi=1n;
 while(c*hi**p<=K)hi*=2n;
 while(hi-lo>1n){const z=(hi+lo)/2n;if(c*z**p<=K)lo=z;else hi=z;}
 return lo;
}
function row(m,k,w){
 const N=m*m*w;let A=1n,B=1n;
 for(let j=0;j<k;j++) [A,B]=[A+N*B,A+(N+1n)*B];
 return m*w*A*B;
}
let tested=0;
function check(m,k,K){
 const w=cut(m,k,K); let W=w;
 if(w&&row(m,k,w)>K)W--;
 if(row(m,k,W+1n)<=K||(W&&row(m,k,W)>K))throw Error("wrong cutoff");
 tested++;
}
for(let m=2n;m<=12n;m++)for(let k=1;k<=21;k++)for(let w=1n;w<=150n;w++){
 const K=row(m,k,w),p=BigInt(2*k+1),c=m**BigInt(4*k+1),N=m*m*w;
 if(K<c*w**p||K>m*w*(N+2n)**BigInt(2*k))throw Error("integer sandwich");
 check(m,k,K-1n);check(m,k,K);check(m,k,K+1n);
 const B=c*w**p;check(m,k,B-1n);check(m,k,B);
}
if(tested!==173250)throw Error("test count");
```
