# One compatible marked vertex lowers the labeled Gram collision to sixteen

December 10, 2026. [Gauss's order-19 doubly regular pair](tournament_labeled_gram_collision_doubly_regular_20261210.md) loses H in the labeled Gram, while the earlier order-15 catalogue pair has matching H but already different endpoint profiles. Its first labeled column is shared, so a **single nonuniform connector** can expose the difference without changing the Gram. This gives two strongly connected order-16 tournaments with identical labeled raw and centered Gram matrices and identical labeled scores, but path counts **524,094,993 and 524,104,341**.

## The compatible attachment condition

For a skew sign matrix S and one new vertex, let u∈{−1,1}^n be its incoming-sign column, so the enlargement is
    A(S,u)=[S u; −u^T 0].
Then
    A(S,u)^2=[S²−u u^T, S u; −u^T S, −u^T u].
Therefore if S²=T² and (S−T)u=0, the enlarged labeled raw Gram matrices agree. If also S1=T1, their enlarged labeled scores are identical, and their centered Gram matrices agree because
    (PAP)^T(PAP)=P A^T A P−r r^T/(n+1),   r=A1.
In the order-15 catalogue pair the old scores vanish, and column 0 agrees (the first row is literally identical). Use u=2e₀−1, so only vertex 0 points to the connector and the connector points to all other old vertices. This has (S−T)u=0. The old regular tournaments are strong, and the connector has an incoming and an outgoing arc to that component, so both enlarged boards are strong.

For the inverse-precision two-bank model the raw within-bank covariance is a function of the identical labeled A². The projected precision spectra also agree: the labeled raw and centered Gram matrices determine the corresponding skew spectra, so the cofactor argument from the six-vertex spectral note applies. These agreements do not suppress the difference in path counts.

## Exact replay

The binary rows are the order-15 catalogue rows in the cited note. The code checks the claimed matrix identities and both counts directly; the numerical range is below the safe integer limit.

```js
const rows=["111111100000001110001111000100111010011101101011101010011101000100111010010111110100010110001011001010101","111111100000001110001111000100111010011110100111100110101101001000111001010111110100100110101011001010101"];
function add(row,mask) {
const n=16,S=Array.from({length:n},()=>new Int8Array(n));let p=0;
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){S[i][j]=row[p++]==="1"?1:-1;S[j][i]=-S[i][j];}
for(let i=0;i<15;i++){S[i][15]=(mask>>i&1)?1:-1;S[15][i]=-S[i][15];}
return S;}
function H(S){
const n=S.length,N=1<<n,out=S.map(r=>r.reduce((a,x,i)=>a+(x>0?1<<i:0),0));const dp=new Float64Array(n*N);
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
for(let mask=1;mask<N;mask++){let s=mask;while(s){const b=s&-s,i=31-Math.clz32(b),h=dp[mask*n+i];s^=b;if(!h)continue;
let t=out[i]&~mask;while(t){const a=t&-t,j=31-Math.clz32(a);t^=a;dp[(mask|a)*n+j]+=h;}}}
return dp.slice(-n).reduce((s,h)=>s+h,0);}
const A=add(rows[0],1),B=add(rows[1],1);
for(let i=0;i<16;i++){
 if(A[i].reduce((s,x)=>s+x,0)!==B[i].reduce((s,x)=>s+x,0)) throw Error("score");
 for(let j=0;j<16;j++)
   if(A[i].reduce((s,x,k)=>s+x*A[j][k],0)!==B[i].reduce((s,x,k)=>s+x*B[j][k],0))
     throw Error("raw Gram");
}
const a=H(A),b=H(B);
if(a!==524094993||b!==524104341)throw Error("path counts");
```

Uniform attachments have u=±1 and preserve regular Gram identities automatically, but only probe unmarked covers. The new attachment tests one labeled column without violating the quadratic comparison. No minimality below sixteen among all tournaments is claimed.
