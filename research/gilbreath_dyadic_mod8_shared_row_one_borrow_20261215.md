# The first extra carry digit on a shared Gilbreath row

The [mod-4 shared bank](https://github.com/eliottcassidy2000/math/blob/3b7971cbbada3e08fd21f9c76689c1bbfb57c70f/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md) counts the physical union of the Rule 90 supports for B consecutive apices at depth N=2^k. Modulo 8, the extra correction sites correspond to exactly one binary borrow; a width threshold says when the new precision needs **no new addresses**.

For a remaining Pascal depth u, let S_i(u)={j:0≤j≤u and v₂(binomial(u,j))≤i}, and write I={0,…,B−1}. Put F_k=Σ_(u<2^k)|S_0(u)+I| as before, and G_k=Σ_(u<2^k)|S_1(u)+I|. The signed expansion uses correction E=max(left−right,0) modulo 4 on the F_k sites, modulo 2 on the remaining G_k−F_k sites, and no correction reads elsewhere. Its formal bit count is therefore F_k+G_k. This prices bit precision at a fixed named site, not time to reconstruct the actual signs or the entire prime row. The separate linear top term uses binomial coefficients modulo 8.

## Exact recurrence and transition

With R from the preceding bank (B(B−1)/2 if B≤M; otherwise MB−M(M+1)/2 at argument (M,B)), the new recurrence is
```
G_0=B,  G_1=F_1,
G_k = 3G_(k−1) + F_(k−2) − 3R(2^(k−2),B)     (k≥2).
```
To prove it set M=2^(k−1), m=M/2. For u=M+a, 0≤a<M, the one-borrow support contains S_1(a) and its translate by M. A lower-half j>a can also subtract from u if the high bit clears its borrow. To use only one borrow in total, that borrow must start at the last low bit (place m). This requires a<m and produces exactly the extra set m+S_0(a), with no borrows lower down. No other positions arise. If a≥m there are just the two copies.

The two-copy contribution across the upper half initially subtracts R(M,B), as in the mod-4 bank. For a<m the old overlap would have length max(0,B+a−M); replace it by the two adjacent overlaps, each of length max(0,B+a−m), and add the size of the middle copy. These overlap formulas remain exact when all three expanded hulls intersect: for these three disjoint ordered base groups, expand consecutive sorted points by intervals of length B. The total union depends on each consecutive gap via min(B,gap); crossing from one group to the next incurs exactly the displayed overlaps, regardless of any triple intersection. Summing across a<m gives back R(M,B)−R(m,B), subtracts 2R(m,B), and adds F_(k−2), proving the formula.

For k≥2 there are **no new addresses iff B≥2^(k−1)**. At and above that width every mod-4 expanded row already fills its hull: the largest submask gap is at most the largest bit of u. Below that width the row u=M has a gap after its first block, and the newly eligible middle point m adds an address to that gap. Thus the threshold is sharp even though the high precision still requires more bits. At depth 32 and width 16 the bank needs 1,008 sites at both precisions. Modulo 4 that is 1,008 bits, modulo 8 it is 2,016; counting the mod-8 bank separately at every apex would give 9,504 bits. At width 4, there are 516 mod-4 sites and 594 mod-8 sites, with 1,110 total mod-8 correction bits.

This is the prime-array counterpart of the [same marked integer Witt chart under larger lift precision](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md): retaining a location and retaining sufficient precision there are different requirements. Here the statement is exact for the signed Pascal register, not for the original arithmetic box, nor a law for the dependence of actual prime signs.

## Replay

Independent Pascal-mod-8 set enumeration over 320 shape/width pairs and 4,320 output checks on unedited odd prime segments.

```js
const R=(M,B)=>B<=M?B*(B-1)/2:M*B-M*(M+1)/2;
function f(k,B){let z=B;for(let j=1;j<=k;j++)z=3*z-R(2**(j-1),B);return z;}
function g(k,B){if(!k)return B;let z=f(1,B);for(let j=2;j<=k;j++)z=3*z+f(j-2,B)-3*R(2**(j-2),B);return z;}
const P=[[1]];for(let u=1;u<=128;u++)P.push(Array.from({length:u+1},(_,j)=>((P[u-1][j-1]??0)+(P[u-1][j]??0))%8));
function bank(u,B){let f=new Set(),g=new Set();for(let j=0;j<=u;j++)if(P[u][j]%4)for(let i=0;i<B;i++){
 g.add(i+j);if(P[u][j]%2)f.add(i+j);
}return [f.size,g.size];}
let sets=0,apices=0;
for(let k=0;k<=7;k++)for(let B=1;B<=40;B++){
 let a=0,b=0;for(let u=0;u<2**k;u++){let [c,d]=bank(u,B);a+=c;b+=d;}
 if(a!==f(k,B)||b!==g(k,B))throw Error("union count");sets++;
}
const prime=[];for(let n=3;prime.length<512;n+=2)if(!prime.some(p=>p*p<=n&&n%p===0))prime.push(n);
for(let k=1;k<=5;k++)for(let start=0;start<60;start++){
 const N=2**k,B=7+start%17;
 const A=prime.slice(start,start+N+B+1).slice(1).map((p,i)=>(p-prime[start+i])/2);
 const decode=A.slice(0,B).map((_,i)=>P[N].reduce((z,c,j)=>z+c*(N-j&1?-1:1)*A[i+j],0));
 let row=A;
 for(let j=0;j<N;j++){
  const u=N-1-j,next=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  for(let t=0;t<=u;t++)if(P[u][t]%4)for(let i=0;i<B;i++){
   const x=i+t,e=Math.max(0,row[x]-row[x+1]);
   decode[i]+=2*P[u][t]*(u-t&1?-1:1)*(e%(P[u][t]%2?4:2));
  }
  row=next;
 }
 if(row.some((v,i)=>(v-decode[i])%8))throw Error("prime mod eight");
 apices+=B;
}
console.log({sets,apices,f16:f(5,16),g16:g(5,16)});
```
