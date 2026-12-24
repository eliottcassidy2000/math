# A Bernoulli collapse of the Mersenne signed Hamilton forest bank

The [fourth-bit pack contraction](https://github.com/eliottcassidy2000/each-problem/commit/1e1eb6af9fb472cb6119b708852bab1806bf72ec) sums Stirling levels separately. The entire bank can instead be summed exactly. This gives an all-bit support filter, and a short fifth-bit formula.

Use the source convention: the ordered signed Hamilton path sum is Z. A disjoint odd-cycle pack has s cycles and defect D=Σ_C (|C|−1); the empty pack has s=D=0. Its contribution in the forest contraction is 2^s times

    W_n(D) = Σ_(k=0)^n (−2)^k (n−k)! S(n−D,n−k).

Here S is Stirling of the second kind. Set m=n−D. The EGF for onto maps converts the sum to

    W_n(D) = (−2)^n m! [x^m] 1/(1−(e^x−1)/(−2))
           = (−2)^n m! [x^m] 2/(1+e^x).

The infinite geometric series is legitimate for the coefficient because terms with more than m boxes have zero coefficient. If n is odd then m is odd. Set N=m+1 and use the Bernoulli convention x/(e^x−1)=Σ B_j x^j/j!, so B_1=−1/2. Subtracting twice the series at 2x from the one at x gives the exact coefficient

    W_n(D) = 2^(n+1)(2^N−1) B_N / N.

In particular v₂(W_n(D))=n−v₂(N). One need not invoke the full Bernoulli denominator theorem: 2B_j is a 2-adic integer for all j and is odd for j positive even. To see this, induct over positive even j in the Bernoulli recurrence, noting B_1=−1/2 and B_j=0 at odd j>1. The coefficient of B_j is j+1 (odd). Mod 2 the lower positive even binomial sum, from 2 to j−2 in row j+1, is even (subtract the zeroth and jth terms from the even-index sum). The j=1 term is odd after doubling and the constant term is even.

## All-bit cutoffs and fifth-bit table

For n=2^a−1 normalize by 2^(n−a). An individual nonempty pack contributes with **exact** valuation s+a−v₂(D), since N=2^a−D and 0<D<2^a. To contribute modulo 2^h it must satisfy s<h and v₂(D)≥a+s−h+1. The empty pack has valuation 0. This is termwise; it does not prevent cancellations between packs.

For a≥7, put B=2^a. The full normalized Z modulo 32 has empty contribution 31 and the following weights per pack, with all omitted defects zero:

| Number of cycles | Defect D | Weight mod 32 |
|---|---|---:|
| 1 | B/2 | 28 |
| 1 | B/4, 3B/4 | 8, 24 |
| 1 | odd multiples of B/8 | 16 |
| 2 | B/2 | 24 |
| 2 | B/4, 3B/4 | 16 |
| 3 | B/2 | 16 |

Reducing this table mod 16 leaves exactly three one-cycle defects and the half-size two-cycle slice. The statement at smaller a is given by the exact coefficient, including cases with no realizable pack of a specified defect. These are counts of literal disjoint packs, not products of single-cycle counts.

For completeness the units in the table follow from a short power sum. For even N≥4 and h≥2, the Bernoulli polynomial identity at M=2^h gives

    2B_N ≡ 2^(1−h) Σ_(j=0)^(2^h−1) j^N  (mod 2^h).

Indeed after dividing the power sum by M and doubling, the term with M¹ vanishes because B_(N−1)=0; all terms M^(i−1) for i≥3 gain at least (i−1)h−v₂(i)≥h. If N≥2h−1 and 2^(2h−3)|N, each even summand vanishes mod 2^(2h−1) and each odd summand is 1 there. Thus 2B_N≡1 mod 2^h in this range. Use h=5 at the empty pack, h=3 at the half defect for one cycle, h=2 at the one-cycle quarters and the two-cycle half. The last layer uses only oddness. In each case the remaining factor for the odd unit is −(N/2^v₂(N))^−1 at the required precision. Replay: 254 exact kernel comparisons and 762 mod-32 weight checks.

```js
(() => {
const mod=(x,n)=>(x%n+n)%n;
const v2=x=>{if(x<0n)x=-x;if(!x)return Infinity;let v=0;while(!(x&1n)){x>>=1n;v++;}return v;};
const max=255,B=Array.from({length:max+1},()=>[]),S=Array.from({length:max+1},()=>Array(max+1).fill(0n)),fac=[1n],t=[1n];
S[0][0]=1n;B[0]=[1n];
for(let m=1;m<=max;m++){
 B[m]=Array.from({length:m+1},(_,i)=>(B[m-1][i-1]||0n)+(B[m-1][i]||0n));
 for(let k=1;k<=m;k++)S[m][k]=S[m-1][k-1]+BigInt(k)*S[m-1][k];
 fac.push(fac[m-1]*BigInt(m));
 let z=0n;for(let i=0;i<m;i++)z-=B[m][i]*(1n<<BigInt(m-i-1))*t[i];
 t.push(z);
}
let weights=0,fifth=0;
for(let a=2;a<=8;a++){
 const E=1<<a,n=E-1,den=1n<<BigInt(n-a);
 for(let D=0;D<n;D+=2){
 const m=n-D,N=m+1;let W=0n;
 for(let k=0;k<=n;k++)W+=(-2n)**BigInt(k)*fac[n-k]*S[m][n-k];
 if(W!==-(1n<<BigInt(n-m))*t[m]||W%den||v2(W/den)!==a-v2(BigInt(N)))throw Error("weight");
 weights++;
 if(a>=7)for(let s=D===0?0:1;s<=(D===0?0:4);s++){
 const V=mod((W/den)*(1n<<BigInt(s)),32n);
 let E5=D===0?(s===0?31:0):0;
 if(D>0&&s===1){if(D===E/2)E5=28;else if(D===E/4)E5=8;else if(D===3*E/4)E5=24;else if(D%(E/8)===0)E5=16;}
 if(D>0&&s===2){if(D===E/2)E5=24;else if(D===E/4||D===3*E/4)E5=16;}
 if(D>0&&s===3&&D===E/2)E5=16;
 if(V!==BigInt(E5))throw Error([a,D,s,V,E5].join());fifth++;
 }
 }
}
return {weights,fifth};
})()
```
