# The sixth Hamilton bit needs a four-cycle orbit even with no mirror center

The [mod-32 mirror ledger](heraclitus_self_converse_hamilton_mirror_mod32_20261211.md) does not determine the sixth bit, even if all seven of its counts are recorded **exactly**. Two order-24 fixed-point-free self-converse tournaments have identical
\[
 (q,i,j,P,K,P_3,D)=(0,0,8409,35356308,0,40969104,4872),
\]
but have 1,600,240,009 and 1,596,402,025 Hamilton paths, respectively \(9\) and \(41\) modulo 64. Here \(D\) is the number of disjoint pairs of mirror packets, as in the preceding result. No minimum order is asserted.

## The next read at every order

Retain notation from the mod-32 ledger. Let \(P_4\) count nonfixed reflection orbits on collections of four vertex-disjoint odd cycles. Let \(K_2\) count a fixed odd cycle together with two mutually disjoint mirror packets, both disjoint from that fixed cycle. Then
\[
  H\equiv 1+2q+4i+8(j+P+K)+16(P_3+D)+32(P_4+K_2)\pmod{64}.
\]
Indeed the [Irving–Omar collection formula](https://arxiv.org/html/2412.10572v3#S3.SS4) assigns \(2^r\) to an unordered disjoint collection of \(r\) directed odd cycles. The size-four collections have count \(D+2P_4\). The fixed size-five collections are exactly those counted by \(K_2\), since two fixed odd cycles cannot be disjoint (each contains the unique fixed vertex). All nonfixed size-five collections occur in pairs. This proves the displayed formula. At fixed-point-free reversal \(K_2=0\). Below order 12 both new terms vanish, so a witness must have order at least 12.

## Generating the exact witness by a palindromic sum

For an arbitrary tournament \(U\), write \(F_U(t)=\sum_r u_rt^r\) for its odd-cycle packing polynomial (\(u_0=1\)). Take the ordinal sum \(T=U\oplus U^{\rm op}\), all cross arcs pointing forward, and reverse by interchanging the two copies at corresponding vertices. Every cycle remains inside a copy. Consequently the total packing polynomial of \(T\) is \(F_U(t)^2\), and the **mirror-packet** polynomial is \(F_U(t)\), since each packet uses one cycle in each copy, and packets are disjoint precisely when their first-copy cycles are disjoint. In particular
\[
\begin{aligned}
(q,i,j,P,K,P_3,D)&=(0,0,u_1,\tbinom{u_1}{2}+u_2,0,u_3+u_1u_2,u_2),\\
P_4&=u_4+u_1u_3+\tbinom{u_2}{2}.
\end{aligned}
\]
Hamilton paths traverse the two blocks in order, so \(H(T)=H(U)^2\). Thus any two \(U\)'s having the same first three coefficients but opposite parity at the fourth lift to the desired obstruction. A central acyclic singleton, or matched acyclic end padding, leaves both polynomials and all these reads unchanged. This extends the examples to all even orders at least 24 and odd orders at least 25; these are not strong tournaments.

Here are two 12-vertex row-mask outputs in increasing vertex order (bit \(i\) names vertex \(i\)):
\[
\begin{array}{c|l|rrrr|r}
 &\text{out-neighbor masks}&u_1&u_2&u_3&u_4&H(U)\\ \hline
 U_1&4088,1757,745,4032,4076,970,3712,1536,3270,256,2596,678
     &8409&4872&456&3&40003\\
 U_2&4088,2809,3691,1984,2028,4040,3840,3908,1542,2048,514,1304
     &8409&4872&456&0&39955
\end{array}
\]
The first and second lifted values of \(P_4\) are 15,700,263 and 15,700,260. The exact old ledger therefore forgets the new bit. This concerns the whole tournament count, unlike a collision of marked cycle subdecks alone. The order-12 lower bound is not known to be achievable.

## Replay

The certificate independently enumerates each directed odd cycle from its least vertex, packs disjoint cycles by whether the least available vertex is unused or in a specified cycle, and checks each Hamilton count using a different endpoint dynamic program. The search that found these row masks is not needed to verify the witness.

```js
const U=[
[4088,1757,745,4032,4076,970,3712,1536,3270,256,2596,678],
[4088,2809,3691,1984,2028,4040,3840,3908,1542,2048,514,1304]];
function replay(A){
 for(let i=0;i<A.length;i++){if(A[i]>>i&1)throw Error('loop');for(let j=i+1;j<A.length;j++)if((A[i]>>j&1)+(A[j]>>i&1)!==1)throw Error('arc');}
 const n=A.length,N=1<<n,F=N-1,c=new Int32Array(N),idx=b=>31-Math.clz32(b);
 for(let i=0;i<n;i++){
  const avail=F^((2<<i)-1), root=1<<i;
  function go(u,S,k){
   if(k>=3&&(k&1)&&(A[u]&root))c[S]++;
   for(let b=A[u]&avail&~S;b;b&=b-1){const a=b&-b;go(idx(a),S|a,k+1);}
  }
  go(i,root,1);
 }
 const p=Array.from({length:N},()=>[0,0,0,0,0]);p[0][0]=1;
 for(let S=1;S<N;S++){
  const u=S&-S,R=S^u;
  for(let j=0;j<=4;j++)p[S][j]=p[R][j];
  for(let T=R;T;T=(T-1)&R){
   const W=T|u;if(c[W])for(let j=1;j<=4;j++)p[S][j]+=c[W]*p[S^W][j-1];
  }
 }
 const H=new Uint32Array(n*N);for(let i=0;i<n;i++)H[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++)for(let b=S;b;b&=b-1){
  const i=idx(b&-b),h=H[S*n+i];if(h)for(let t=A[i]&~S;t;t&=t-1){const a=t&-t;H[(S|a)*n+idx(a)]+=h;}
 }
 const h=H.slice(F*n).reduce((z,x)=>z+x,0),[one,u,v,w,b]=p[F];
 if(h!==one+2*u+4*v+8*w+16*b)throw Error('independent Hamilton check');
 return {pack:p[F],h,H:h*h,old:[0,0,u,u*(u-1)/2+v,0,w+u*v,v],P4:b+u*w+v*(v-1)/2};
}
const V=U.map(replay);
if(JSON.stringify(V.map(v=>v.pack))!==JSON.stringify([[1,8409,4872,456,3],[1,8409,4872,456,0]]))throw Error('pack');
if(JSON.stringify(V[0].old)!==JSON.stringify(V[1].old)||(V[0].H-V[1].H)%64!==32)throw Error('mirror');
console.log(V);
```
