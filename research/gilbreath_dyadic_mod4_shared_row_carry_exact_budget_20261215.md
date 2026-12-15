# Consecutive Gilbreath apices share an exact mod-4 carry bank

The [single-apex Kummer bank](https://github.com/eliottcassidy2000/math/blob/a3a4735b70a5944767ac008c4edf202691894b72/research/gilbreath_dyadic_apex_fold_bits_by_kummer_borrows_20261214.md) and [signed prime-panel gate](https://github.com/eliottcassidy2000/math/blob/66cdbb65ba6d65c9cb50c4e15c07cb0ad4df5953/research/gilbreath_dyadic_mod12_signed_pascal_carry_20261215.md) work one output at a time. For consecutive outputs, the fold signs can be read at shared physical addresses. Their union has an exact count, with a substantial saving.

Take any integer starting row A (use the half-gap array for primes), iterate absolute differences, and ask for B consecutive outputs at depth N=2^k, k≥1, modulo 4. Put E_j(i)=max(A_j(i)−A_j(i+1),0) mod 2 for each directed fold, where A_j is its actual input row. By the signed expansion and Lucas parity, the output at i is
```
A_0(i)+2A_0(i+N/2)+A_0(i+N)
 + 2 Σ_(j=0…N−1) Σ_(v submask of N−1−j) E_j(i+v)     (mod 4).
```
The linear top uses just the endpoints and midpoint because for 0<v<N, the binomial valuation is k−v₂(v). The correction reads only one bit at a named address and can be reused for any output asking for that address.

Let S(u) be the submasks of u, and F_k(B)=Σ_(0≤u<2^k) |S(u)+{0,…,B−1}|. Then the exact size of the union of possible correction reads is F_k(B). It satisfies
```
F_0(B)=B
F_k(B)=3F_(k−1)(B)−R(2^(k−1),B)
R(M,B)=B(B−1)/2 if B≤M;  M B−M(M+1)/2 otherwise.
```
To see it, split u at its high bit M. If u<M, the higher partner has submask set S(u) ∪ (M+S(u)). After adding the B-length address interval, the intersection of those two copies is exactly their hull overlap, with length max(0,B+u−M). Indeed the overlap is contained in the last B-block of the low copy and the first B-block of the high copy: max S(u)=u<M and min S(u)=0. Summing over u gives R. This proof uses the physical translates of one bank; treating the mask positions independently would miss the overlap.

For B=2^b≤N the closed form is
```
F_k(B) = [3^(k−b)(5B²−B)+B(B−1)]/4.
```
At k=b, the union for each u is the entire interval from 0 through u+B−1, since successive submask differences cannot exceed u<B. Sum those lengths and iterate the constant subtraction for k>b. In particular a width-32 strip at depth 32 takes 1,520 distinct named carry sites, not 7,776 separate sites. For B=N the count is (3N²−N)/2; for B≥N it is N B+N(N−1)/2.

This is necessarily the union for a bank that reads named, independent formal correction bits: any site in that union can change some answer. It is **not** a lower bound for computing the actual prime signs by another method. The signs are dependent on their feeds. Knowing the union helps compare joint and marginal tests without pretending a block of apices is independent, but does not bound the actual signs, produce a two-collar joint law, or settle the wall from 2.

Here the [shared Witt return test](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md) suggests the useful distinction: count tests on one fixed marked chart, not the sum of separately priced tests. This result prices the Gilbreath chart, not new admissible pools in the Lean comparison.

## Replay

320 exact set comparisons and 4,320 outputs on unedited consecutive odd-prime segments.

```js
function count(k,B){
 let f=B;
 for(let j=1;j<=k;j++){const M=2**(j-1);f=3*f-(B<=M?B*(B-1)/2:M*B-M*(M+1)/2);}
 return f;
}
for(let k=0;k<=7;k++)for(let B=1;B<=40;B++){
 let brute=0;for(let u=0;u<2**k;u++){
  const s=new Set();for(let j=0;j<=u;j++)if((j&u)===j)for(let a=0;a<B;a++)s.add(j+a);
  brute+=s.size;
 }if(count(k,B)!==brute)throw Error("support count");
}
const prime=[];for(let n=3;prime.length<512;n+=2)if(!prime.some(p=>p*p<=n&&n%p===0))prime.push(n);
let checks=0;
for(let k=1;k<=5;k++)for(let start=0;start<60;start++){
 const N=2**k,B=7+start%17;
 const A=prime.slice(start,start+N+B+1).slice(1).map((p,i)=>(p-prime[start+i])/2);
 const decode=A.slice(0,B).map((x,i)=>x+A[i+N]+2*A[i+N/2]);
 let row=A, reads=0;
 for(let j=0;j<N;j++){
  const u=N-1-j, next=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  const source=new Set();
  for(let t=0;t<=u;t++)if((t&u)===t)
   for(let i=0;i<B;i++) {const z=i+t;source.add(z);
    if(row[z]>row[z+1])decode[i]+=2*((row[z]-row[z+1])%2);
   }
  reads+=source.size;row=next;
 }
 if(reads!==count(k,B)||row.some((v,i)=>(v-decode[i])%4))throw Error("actual prime replay");
 checks+=B;
}
console.log(320,checks);
```
