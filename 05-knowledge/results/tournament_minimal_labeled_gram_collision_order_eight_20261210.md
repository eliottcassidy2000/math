# Eight is the first labeled centered Gram collision in tournament path counts

December 10, 2026. Shrinks the [order-19 doubly regular witness](tournament_labeled_gram_collision_doubly_regular_20261210.md), using induced pieces of the first [order-15 catalogue tournament](https://users.cecs.anu.edu.au/~bdm/data/drtourn15.txt). It also joins the labeled-Gram obstruction to the [two-connector path-cover register](https://github.com/eliottcassidy2000/math/commit/e5186d0a6b91e8b258ce854ac21367dcdcc7ad7d). Exact enumeration certifies that **eight is minimal**, and explicit constructions give strongly connected counterexamples at every order at least eight.

## Explicit first pair

Default rule on labels 0 through 7: the larger label beats the smaller. Reverse the listed pairs:

- A: \(01,02,03,04,12,15,16,17,23,24,27,36,45,46,47,57\).
- B: \(01,02,05,06,12,13,14,17,25,26,27,45,47,56,57\).

In lexicographic upper-triangle binary encoding their masks are 97680527 and 121869235. These are induced in the same order-15 tournament on the respective *ordered* vertex lists \((0,1,4,5,7,8,9,10)\) and \((7,8,5,4,0,1,9,3)\). Both are strong, with the same labeled scores \((1,1,-1,-3,3,1,-1,-1)\). Their raw skew Gram matrices are exactly equal in those labels, hence their centered Gram matrices are also equal. Yet
\[
 (H(A),H(B))=(539,531).
\]
Both the equality and these counts are checked below.

Let \(S\) be the skew signs, \(r=S\mathbf1\), and \(P=I-J/n\). For the centered Gram formula use \(M=nPSP\) and \(G=SS^T\):
\[
 (MM^T)_{ij}=n^2G_{ij}-n r_i r_j+n((Sr)_i+(Sr)_j)+\|r\|^2.
\]
To exhaust n up to seven, one may retain only boards whose centered Gram diagonals are sorted. Any labeled collision can be simultaneously relabeled to have this property, since the two diagonal vectors are identical. In particular this test does not require knowing or matching their scores. Counts of retained labeled boards and distinct labeled centered Gram matrices are 1956/439 at n=6 and 22552/7112 at n=7. No key has differing H. Orders below six are also covered by the [centered-spectral enumeration](tournament_clock_spectral_collapse_order_six_20261210.md). Thus eight is minimal even for the bare labeled centered Gram matrix.

## Strong amplification

For order nine append an extra vertex with \(w=S_{\cdot,8}\) equal to \(+1\) at vertices 0 and 1 and \(-1\) elsewhere, in both A and B. Direct multiplication gives \((S_A-S_B)w=0\). The skew square of \(\left(\begin{smallmatrix}S&w\\-w^T&0\end{smallmatrix}\right)\) has old block \(S^2-ww^T\) and off-diagonal block \(Sw\), so the enlarged raw Gram matrices agree; labeled scores again agree. The mixed orientation of the new vertex preserves strong connectivity, and the counts become \(1755\) and \(1695\).

For any nonempty board T put \(F_T(2)=\sum_{U\subseteq V(T)}H(T[U])H(T[V\setminus U])\), with \(H(\emptyset)=1\). Direct counts here give \(F_A(2)=7544\) and \(F_B(2)=7512\). Both F(2) and H multiply under ordinal joins: each induced path concatenates its paths in the constituent blocks. Place two singleton vertices u,v around the whole resulting board by \(T\to u\to v\to T\). The extension is strong even if its core T is not. If u appears before v on a path, they must be adjacent because u has no other out-neighbor; the two T-runs before and after give \(F_T(2)\) choices. If v appears first among the two, it must start the path and u must end it, giving \(H(T)\) choices. Thus the closure has \(F_T(2)+H(T)\) paths.

Both ordinal joins and this external closure preserve equality of the raw Gram and scores: the exterior blocks are all-ones columns or rows up to signs, so all cross terms use only the original scores. Therefore for every \(m\ge0\), joining a transitive m-vertex tail and closing gives strong boards of order \(10+m\), with equal labeled Gram, but counts \(539+7544\,2^m\) and \(531+7512\,2^m\). Ordinal-joining k copies before closing gives the stronger exponential gap at order \(8k+2\):
\[
       539^k+7544^k\quad\hbox{versus}\quad531^k+7512^k .
\]
This agrees with the prior spectral amplification mechanism, but the data matched here are the full labeled matrices, not just spectra.

## Exact certificate and exhaustive replay

~~~js
const pc=x=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
  return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function paths(out){
  const n=out.length,N=1<<n,dp=new Float64Array(n*N),H=new Float64Array(N);
  H[0]=1;
  for(let i=0;i<n;i++) dp[n*(1<<i)+i]=1;
  for(let mask=1;mask<N;mask++) for(let i=0;i<n;i++){
    const a=dp[mask*n+i];H[mask]+=a;if(!a) continue;
    let v=out[i]&~mask;
    while(v){let b=v&-v;v^=b;dp[(mask|b)*n+31-Math.clz32(b)]+=a;}
  }
  return H;
}
function data(out){
  const n=out.length,r=out.map(v=>2*pc(v)-n+1),r2=r.reduce((t,x)=>t+x*x,0);
  const sr=out.map((v,i)=>{let t=r[i];while(v){let b=v&-v;v^=b;t+=2*r[31-Math.clz32(b)];}return t;});
  const raw=(i,j)=>i===j?n-1:n-2-2*pc((out[i]^out[j])&~((1<<i)|(1<<j)));
  return {r,raw,cent:(i,j)=>n*n*raw(i,j)-n*r[i]*r[j]+n*(sr[i]+sr[j])+r2};
}
function strong(out){
  const n=out.length;
  return out.every((_,i)=>{
    let s=1<<i;
    for(let p=0;p<n;p++)for(let j=0;j<n;j++)if(s>>j&1)s|=out[j];
    return s===(1<<n)-1;
  });
}
function decode(n,mask){
  let e=0,out=Array(n).fill(0);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    if(mask>>e++&1)out[i]|=1<<j;else out[j]|=1<<i;
  }
  return out;
}
const A=decode(8,97680527),B=decode(8,121869235),a=data(A),b=data(B);
for(let i=0;i<8;i++)for(let j=0;j<8;j++)
  if(a.r[i]!==b.r[i]||a.raw(i,j)!==b.raw(i,j)||a.cent(i,j)!==b.cent(i,j))throw Error('Gram');
for(const [out,h,f,h9] of [[A,539,7544,1755],[B,531,7512,1695]]){
  let H=paths(out);
  if(!strong(out)||H[255]!==h||H.reduce((s,x,i)=>s+x*H[255^i],0)!==f)throw Error('count');
  let v=out.map((x,i)=>i<2?x|(1<<8):x).concat(252);
  if(!strong(v)||paths(v)[511]!==h9)throw Error('nine');
}
for(let n=2;n<=7;n++){
  let pairs=[],out=Array.from({length:n},(_,i)=>(1<<i)-1),tab=new Map(),kept=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
  // Gray order updates exactly one edge, starting with the default downward board.
  for(let u=0;u<(1<<pairs.length);u++){
    if(u){const [i,j]=pairs[31-Math.clz32(u&-u)];out[i]^=1<<j;out[j]^=1<<i;}
    const f=data(out).cent;
    if(out.some((_,j)=>j>0&&f(j-1,j-1)>f(j,j)))continue;
    kept++;
    let key='';
    for(let i=0;i<n;i++)for(let j=i;j<n;j++)key+=String.fromCharCode(5000+f(i,j));
    const H=paths(out)[(1<<n)-1];
    if(tab.has(key)&&tab.get(key)!==H)throw Error('smaller collision');
    tab.set(key,H);
  }
  if(n===6&&(kept!==1956||tab.size!==439))throw Error('six check');
  if(n===7&&(kept!==22552||tab.size!==7112))throw Error('seven check');
}
~~~

This separates a labeled second-moment object from the marked orientation needed by the path-cover register. It does not prove a new Chan–Pak realizability range.
