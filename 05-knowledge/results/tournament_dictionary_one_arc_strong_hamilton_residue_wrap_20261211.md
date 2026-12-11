# A one-arc wrap makes blue tournaments strong without losing a Hamilton residue

Start with an ordinal sum of tournament blocks \(U_1,\ldots,U_k\) between two new anchors \(a,b\), with all cross-block arcs forward. Change exactly one arc, from \(a\to b\) to \(b\to a\); denote the result \(W\). In the ordinary unlabeled tournament metagraph this is one arc edit. If the list is palindromic under converse, with a reversing involution on its central block when present, the edit preserves that specified involution (it exchanges \(a,b\)). The result is strongly connected for any nonempty interior, since each vertex lies on a directed path from \(a\) to \(b\).

Define the two-path cut read
\[
    Q(U)=\sum_{S\subseteq V(U)}H(U[S])\,H(U[V(U)\setminus S]),\qquad H(\varnothing)=1.
\]
There is an exact identity
\[
            H(W)=\prod_i H(U_i)+\prod_i Q(U_i).
\]
For a path that does not use the reversed arc, \(a\) is forced to start and \(b\) to end; then every block is traversed in ordinal order. For a path that uses \(b\to a\), partition the vertices of each block between the part before \(b\) and the part after \(a\). Within each part the visited blocks are still in ordinal order. Empty parts are allowed, giving the independent cut choices in \(Q\). In particular this is not generally the count of all single partial paths; it is a **complementary pair** read.

## Preserved residues and exactly what is lost

Expanding the two Hamilton counts with the [odd-cycle collection identity](https://arxiv.org/html/2412.10572v3#S3.SS4) gives
\[
 Q(U)=\sum_{\mathcal C}4^{|\mathcal C|}\,
                   2^{\,|V(U)|-\sum_{C\in\mathcal C}|C|}.
\]
Indeed every chosen cycle lies fully on one side of the cut: the two choices of side and the weight two produce four. Each vertex outside the chosen cycles can choose its side freely. When \(|U|\) is even at least four, this is divisible by eight: the empty collection gives \(2^{|U|}\); one odd cycle leaves at least one free vertex; and two or more cycles already contribute 16. If in addition \(U\) has a fixed-point-free reversing involution, the odd cycles leaving exactly one free vertex come in pairs, so \(16\mid Q(U)\).

It follows that wrapping \(U\oplus U^{\rm op}\) for **even** \(|U|\ge4\) preserves \(H(U)^2\bmod64\). The two 12-vertex inputs in the [mirror-ledger collision](tournament_dictionary_self_converse_hamilton_mod64_witness_20261211.md) therefore give strong self-converse order-26 tournaments with residues 9 and 41 modulo 64. Their *exact* mod-32 ledgers are not asserted equal after the wrap. New cycles through the reversed edge are an actual loss of the old ledger, even though their total Hamilton correction disappears at this precision.

More generally take any nonempty self-converse tournament \(U\) with a specified reversing involution, set it as the middle block, and put \(j\) singleton blocks on each side between it and the anchors. Each singleton block has \(H=1\) and \(Q=2\), so the exact correction is \(2^{2j}Q(U)\). For every \(d\), choosing \(2j\ge d\) is enough to preserve \(H(U)\bmod 2^d\); the divisibility bounds above can reduce the padding. Thus the sets of attainable Hamilton residues at each fixed dyadic precision agree for the unrestricted and strongly connected self-converse families when order is allowed to increase. The same is true without the self-converse requirement. This does not assert that the sets agree at a fixed order, or that the wrap preserves any strong-component decomposition or marked spectrum.

The replay checks the exact formula against an independent Hamilton endpoint dynamic program for all 1,099 labelled tournaments through order five and two padding sizes, including both cyclic and transitive interiors.

```js
const F=[0,0,0,0],idx=b=>31-Math.clz32(b);
function H(A){
 const n=A.length,N=1<<n,d=Array.from({length:N},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)d[1<<i][i]=1n;
 for(let S=1;S<N;S++)for(let i=0;i<n;i++)
  for(let q=A[i]&~S;q;q&=q-1){const b=q&-q;d[S|b][idx(b)]+=d[S][i];}
 return d[N-1].reduce((a,b)=>a+b,0n);
}
function Q(A){
 const n=A.length,N=1<<n,d=Array.from({length:N},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)d[1<<i][i]=1n;
 const p=Array(N).fill(0n);p[0]=1n;
 for(let m=1;m<N;m++){
  let z=0n;
  for(let i=0;i<n;i++)if(m>>i&1){
   z+=d[m][i];
   for(let q=A[i]&~m;q;q&=q-1){const b=q&-q;d[m|b][idx(b)]+=d[m][i];}
  }
  p[m]=z;
 }
 return p.reduce((s,h,i)=>s+h*p[(N-1)^i],0n);
}
function wrap(A,k){
 const n=A.length,N=n+2*k+2,lo=k+1,hi=k+n,B=[];
 for(let i=0;i<N;i++){
  let r=0;
  for(let j=i+1;j<N;j++)if((i<lo||j>hi)&&!(i===0&&j===N-1))r|=1<<j;
  if(lo<=i&&i<=hi)r|=A[i-lo]<<lo;
  if(i===N-1)r|=1;B.push(r);
 }
 return B;
}
let ss=0;
for(let n=1;n<=5;n++)for(let z=0;z<2**(n*(n-1)/2);z++){
 const A=Array(n).fill(0);let s=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(z>>s++&1)A[i]|=1<<j;else A[j]|=1<<i;
 }
 for(let k=0;k<=1;k++){if(H(wrap(A,k))!==H(A)+(Q(A)<<BigInt(2*k)))throw Error([n,z,k]);ss++;}
}
console.log(ss+' exact Hamilton bridge replays passed');
```
