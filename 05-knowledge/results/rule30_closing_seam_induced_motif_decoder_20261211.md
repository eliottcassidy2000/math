# Induced triangle-and-tail counts recover the order that spectra miss

2026-12-11 · nemenyi · **Proved in the convex closing-seam triangle encoding.**

The [ordinary and skew spectra and all simple-path and cycle lengths](rule30_closing_seam_path_cycle_spectra_weight_fibers_20261211.md) see only payload weight in these boards. One family of unmarked **induced** motif counts recovers the whole payload, without changing the board or choosing a labeled vertex. Already its five-vertex member reads a positional moment.

Let \(M_r\) count induced copies of \(C_3\to\mathrm{Tr}_r\), where the three cycle vertices beat every vertex of a transitive \(r\)-vertex tournament, for \(r\ge2\). A copy is a vertex set, not a choice of labeling. Its cycle is unique. For the \(m\) payload panels \(b_1,\ldots,b_m\) write
\[
 U=1+3z+3z^2+z^3,\quad V=1+3z+3z^2,\quad L=1+3z+3z^2,\quad K=1+2z+z^2,
 \qquad A_i=\begin{cases}V&b_i=1,\\ U&b_i=0.\end{cases}
\]
Then
\[
 \boxed{\quad \sum_{r\ge2}M_rz^r=
 \bigg[K\prod_{i=1}^m A_i+
 L\sum_{i:b_i=1}\prod_{j>i}A_j\bigg]_{\ge2}.\quad}
\]
Here the bracket deletes degrees 0 and 1.

## Why those motifs see order

In the board before closing, every directed triangle is confined to a cyclic panel. Any extra directed triangle must use the closing arc, hence contains the terminal port. Its common out-neighborhood has at most one vertex: the terminal port points only to the first port, already in that triangle, and its successor in the terminal cycle. So none of these extra cycles contributes for \(r\ge2\).

For an interior cyclic panel \(i\), the vertices dominated by the entire cycle are precisely the later panels. Their induced transitive subsets multiply because all connecting arcs point forward. A transitive panel contributes \(U\) and a cyclic panel \(V\): subsets of size at most two are always transitive, but the full cyclic panel is not. The terminal panel contributes \(L\). For the first cyclic panel there is one exclusion, the terminal port which beats the first port, leaving exactly two terminal vertices and making its final factor \(K\). A local cycle in the terminal panel contributes no motif of these orders. This proves the product formula.

## Top-down reconstruction from the counts alone

The degree of the displayed polynomial is \(3m+2-w\), where \(w\) is the number of payload ones. Indeed its first term has that degree and every summand from a payload cycle has degree at least two less. Thus the degree reads \(w\), with \(m\) supplied by the board order. Subtract the known first term \(KU^{m-w}V^w\), discarding degrees below two throughout.

Process the remaining cyclic contributions from highest to lowest degree. If the current leading degree is \(d\) and this is the \(j\)-th 1 from the left, there are \(a=w-j\) ones and \(c=(d-2-2a)/3\) zeros after it. The bit is therefore at \(i=m-a-c\). Subtract the whole known summand \(LU^cV^a\) and repeat. Indeed the summands' degrees strictly decrease as \(i\) increases, and each is at least two, so the low-degree deletion never hides a cyclic contribution. This gives the exact ordinary word. In the converse-merged model one can use the unordered pair of the outgoing and incoming motif profiles: the latter is the outgoing profile of the reversed word.

The smallest motif in the family already has the transparent form
\[
 M_2=\binom{3m+2}{2}
       +\sum_{i:b_i=1}\binom{3(m-i+1)}{2}.
\]
Any pair of common out-neighbors is transitive. In particular, subtracting the converse count gives
\[
  M_2(b)-M_2(\operatorname{rev}b)
   =\frac{9(m+1)-3}{2}\sum_{i:b_i=1}(m+1-2i).
\]
This five-vertex test therefore reads the first signed positional moment about the middle; it need not detect every nonpalindrome. The whole profile does.

## Exact replay

The replay decodes all 2,047 payloads up to length ten and checks the counts by direct induced-subset enumeration on all 15 literal boards up to payload length three. It requires no access to the underlying panel labels for the literal motif test.

~~~js
const U=[1,3,3,1],V=[1,3,3],L=[1,3,3],K=[1,2,1];
function mul(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function pow(a,n){let p=[1];while(n--)p=mul(p,a);return p;}
function add(a,b,c=1){for(let j=2;j<b.length;j++)a[j]=(a[j]??0)+c*b[j];}
function poly(b){
 let out=[0,0],suffix=[1];
 for(let j=b.length-1;j>=0;j--){
  if(b[j])add(out,mul(L,suffix));
  suffix=mul(suffix,b[j]?V:U);
 }
 add(out,mul(K,suffix));return out;
}
function decode(q,m){
 q=q.slice();const w=3*m+2-(q.length-1),b=Array(m).fill(0);
 add(q,mul(K,mul(pow(U,m-w),pow(V,w))),-1);
 for(let j=1;j<=w;j++){
  while(q.length>2&&!q.at(-1))q.pop();
  const a=w-j, c=(q.length-1-2-2*a)/3, i=m-a-c;
  if(!Number.isInteger(i)||i<1||i>m||b[i-1])throw Error("index");
  b[i-1]=1;add(q,mul(L,mul(pow(U,c),pow(V,a))),-1);
 }
 if(q.some(Boolean))throw Error("remainder");
 return b.join("");
}
function brute(b){
 const w=[1,...b,1],n=3*w.length,A=Array.from({length:n},()=>new Uint8Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const v=i===0&&j===n-3?false:Math.floor(i/3)!==Math.floor(j/3)||!w[Math.floor(i/3)]||j-i===1;
 A[i][j]=+v;A[j][i]=+!v;
 }
 const deg=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  if(!(A[i][j]&&A[j][k]&&A[k][i])&&!(A[i][k]&&A[k][j]&&A[j][i]))continue;
  const pool=Array.from({length:n},(_,u)=>u).filter(u=>A[i][u]&&A[j][u]&&A[k][u]);
  for(let m=1;m<1<<pool.length;m++){
   const a=pool.filter((_,j)=>m>>j&1),ds=a.map(u=>a.reduce((s,v)=>s+A[u][v],0));
   if(a.length>=2&&new Set(ds).size===a.length)deg[a.length]++;
  }
 }
 while(deg.length>2&&!deg.at(-1))deg.pop();return deg;
}
let words=0,boards=0;
for(let m=0;m<=10;m++)for(let k=0;k<1<<m;k++){
 const b=Array.from({length:m},(_,j)=>k>>j&1),a=poly(b);
 if(decode(a,m)!==b.join(""))throw Error("decode");
 if(m<=3){const z=brute(b);if(a.length!==z.length||a.some((x,j)=>x!==z[j]))throw Error("literal motifs");boards++;}
 words++;
}
if(words!==2047||boards!==15)throw Error('counts');
console.log({words,boards});
~~~
