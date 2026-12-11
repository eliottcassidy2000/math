# The lag-four Rule 30 probability clock has an exact dyadic Smith law
2026-12-11 · nemenyi · binary square charts

[Hardy's lag-two chart](https://github.com/eliottcassidy2000/math/blob/297b152572b53b9e3365c7456fb737ef5dc80796/05-knowledge/results/hardy_rule30_lag_two_unimodular_binary_clock_20261211.md) separates binary support from output probabilities. At lag four, the **conditional probability** chart with the two terminal right bits fixed arbitrarily still recovers all input distributions and works over every odd modulus. Its cleared Smith factors follow a two-state recurrence rather than a binomial one. Their rank modulo 2 is Fibonacci.

Fix \(d\ge0\) and a two-bit terminal right guard. Rows range over the \(d\) free earlier right bits \(b_0,\ldots,b_{d-1}\); columns are the first \(d\) interior left outputs \(x_0,\ldots,x_{d-1}\), with the final free left pivots discarded. Keep the fair \(d+1\) free penultimate bits \(y_0,\ldots,y_d\) of the [two-column retiming](https://github.com/eliottcassidy2000/math/commit/190746b82e3f0d4a0c05aa1105d670ae55f112b7). Denote by \(M_d\) the square count matrix before division by \(2^{d+1}\), and by \(Z_d\) the same chart counted only with \(y_0=0\) (its row sums are \(2^d\)).

There are integral row and column equivalences
\[
M_d\ \sim\ (2M_{d-1})\oplus Z_{d-1},\qquad
Z_d\ \sim\ M_{d-1}\oplus Z_{d-1},
\quad M_0=[2],\ Z_0=[1].
\]
They hold with the same terminal guard throughout and with no other assumption on that guard. In particular, all factors are powers of two. If \(m_d(s),z_d(s)\) record multiplicities of Smith factors \(2^j\) as coefficients of \(s^j\), then
\[
m_0=s,\quad z_0=1,\qquad m_d=s m_{d-1}+z_{d-1},\quad z_d=m_{d-1}+z_{d-1}.
\]
Thus \(\mathrm{rank}_{\mathbb F_2}M_d=F_d\) with \(F_0=0,F_1=1\), while \(\mathrm{rank}_{\mathbb F_p}M_d=2^d\) for any odd prime \(p\). For \(d\ge1\), \(|\det M_d|=2^{(d+3)2^{d-2}}\). For example \(d=3\) gives the eight orders \(1,1,2,2,4,4,4,16\). This counts the weights, not the unweighted support matrix; it does not prove lossless single-output decoding or address a single-seed orbit.

## Local rule

All bit formulas below are over \(\mathbb F_2\). At one step write \(i=b_t,j=b_{t+1},k=b_{t+2},a=y_t,c=y_{t+1}\). The original two-column rule gives the low retimed bit \(v=j\oplus(a\vee i)\), the high initial bit \(v'=k\oplus(c\vee j)\), and the high updated penultimate bit \(c'=c\oplus(a\vee v)\). The output is \(x=v'\oplus(c'\vee v)\). Equivalently
\[
x=k\oplus
\begin{cases}
 a(1\oplus c\oplus j), & i=0,\\
 1\oplus c\oplus ja, & i=1.
\end{cases}
\]
This retains both terms in the last XOR when implementing the backward step in a packed word.

## The integral block eliminations

Order columns by the first left bit, row pairs by the first right bit, and preserve common suffix order. Replace the pair of output columns by their sum and their bit-1 column, an integral change of determinant one. Subtract the \(i=0\) row from the \(i=1\) row separately for each suffix. The sum-column block is \(2M_{d-1}\) in the top of \(M_d\) and \(M_{d-1}\) in the top of \(Z_d\); the bottom is zero in both. The remaining lower-right block is \(S Z_{d-1}\), where \(S\) is the diagonal sign \((-1)^k\) for each suffix row.

For that last identity, read the output initially by the signed weight \((-1)^x\) before converting to the bit-1 column. In \(M_d\), summing over \(a\), for \(i=0\) the unsigned-\(k\) weight is \(2\,{\bf1}_{c=1\oplus j}\). For \(i=1\) it is \(2(-1)^{1\oplus c}{\bf1}_{j=0}\). Their difference is always \(-2{\bf1}_{c=0}\), independent of \(j\). In \(Z_d\), \(a=0\), so the corresponding difference is \((-1)^{1\oplus c}-1=-2{\bf1}_{c=0}\). The total counts on each pair of rows agree, hence converting the signed difference to the output-1 count cancels the two and the minus sign. This is why an *integral* elimination is possible; a Walsh change of basis would have introduced a factor of two.

Finally, inductively the row lattice of \(M_{d-1}\) is contained in that of \(Z_{d-1}\). The base case is immediate. Every row in the remaining upper-right block is a linear combination of its corresponding suffix count row and the two rows with \(c=0,1\); the latter are \(Z_{d-1}\) and \(M_{d-1}-Z_{d-1}\). Thus the upper-right block lies in the lower row lattice and can be removed by integral row subtraction. After this elimination, with identical column change for \(M_d,Z_d\), the new row-lattice inclusion is exactly the inclusion of \(2M_{d-1}\) in \(M_{d-1}\) in the left block. This simultaneously proves both reductions and their induction invariant.

## Exact replay

Derive every entry from the two-column recurrence rather than the proposed Smith form. Test all 32 local triples/bit-pairs and independently eliminate 64 matrices at 2 and 3, through \(d=7\) for all four guards.


```js

function direct(b,u){
 let v=(b>>>1)^(u|b);
 u^=(u|v)<<1;
 v^=(v<<1)|u;
 return (v>>>1)&1;
}
function predicted(b,y){
 const j=b&1,k=(b>>>1)&1,z=(b>>>2)&1,l=y&1,h=(y>>>1)&1;
 return z^(j?(1^h^(k&l)):(l&(1^h^k)));
}
for(let b=0;b<8;b++)for(let y=0;y<4;y++)if(direct(b,y)!==predicted(b,y))throw Error("truth table");
function matrix(d,a,fix){
 const n=1<<d,A=[];
 for(let b0=0;b0<n;b0++){
   const b=b0+(a<<d), row=Array(n).fill(0);
   for(let y=0;y<2*n;y++){
    if(fix&&(y&1))continue;
    let z=0;
    for(let k=0;k<d;k++)z|=direct(b>>>k,y>>>k)<<k;
    row[z]++;
   }
   A.push(row);
 }
 return A;
}
function vp(x,p){if(!x)return 20;let e=0;while(x%p===0n){e++;x/=p;}return e;}
function inverse(a,b){
 let y=b,v=0n,u=1n;while(y){let q=a/y;[a,y]=[y,a-q*y];[u,v]=[v,u-q*v];}
 if(a!==1n)throw Error("nonunit");return u;
}
function smith(A,p){
 p=BigInt(p);const M=p**20n,n=A.length;
 const norm=x=>(x%M+M)%M;
 A=A.map(r=>r.map(BigInt));const e=[];
 for(let i=0;i<n;i++){
   let v=20,r=i,c=i;
   find:for(let j=i;j<n;j++)for(let k=i;k<n;k++){const w=vp(A[j][k],p);if(w<v){v=w;r=j;c=k;}if(!w)break find;}
   if(v===20)throw Error("singular");
   e.push(v);[A[i],A[r]]=[A[r],A[i]];
   for(let j=0;j<n;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
   const z=p**BigInt(v),u=inverse(A[i][i]/z,M);
   for(let j=i+1;j<n;j++){
    const t=norm(A[j][i]/z*u);if(t)for(let k=i+1;k<n;k++)A[j][k]=norm(A[j][k]-t*A[i][k]);
   }
 }
 return e;
}
const sorted=a=>a.sort((x,y)=>x-y);let m=[1],z=[0],checks=0;
for(let d=0;d<=7;d++){
 for(let a=0;a<4;a++)for(let f=0;f<2;f++){
  const A=matrix(d,a,f), E=f?z:m, got=smith(A,2),odd=smith(A,3);
  if(JSON.stringify(got)!==JSON.stringify(E)||odd.some(v=>v))throw Error(JSON.stringify({d,a,f,E,got,odd}));
  checks++;
 }
 [m,z]=[sorted([...m.map(x=>x+1),...z]),sorted([...m,...z])];
}
console.log({checks,truthTable:32});

```
