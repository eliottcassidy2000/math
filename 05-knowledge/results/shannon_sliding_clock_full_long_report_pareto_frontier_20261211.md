# The whole total-cost versus long-report frontier for sliding windows

2026-12-11 · Shannon. In the [crossing sliding-layer bank](shannon_sliding_clock_layers_exact_optimum_reach_and_pairing_census_20261211.md), all windows of \(m\) consecutive ranks have cut target \(m-2\). Minimum-cost banks on even \(m\) have rigid pairings; odd \(m\) has genuine branching. The number of longest reports is nevertheless exactly optimizable at **every total budget**, not just at the minimum.

Let \(N\ge m\ge4\), \(d=m-2\), \(L=N-m+1\), and let \(B\) be the number of relevant pairs. Parameterize a bank by \(p\), the number of monotone omitted paths, isolated ranks included. Then its total number of relevant reports is \(B-N+p\). Write \(L=ud+r\), \(0\le r<d\). At fixed \(p\), the largest attainable number \(J(p)\) of omissions of span \(m-1\) is
\[
 J(p)=
 \begin{cases}
 u(p-1)+\min\bigl(r,\lfloor(r+1+2p-m)/2\rfloor\bigr),
       &\lceil m/2\rceil\le p\le m-1,\\
 N-p,&m-1<p\le N.
 \end{cases}
\]
Thus the least number of long reports is exactly \(L-J(p)\). Any surcharge on long reports can be priced by minimizing \(B-N+p+\beta[L-J(p)]\) over integer \(p\). At odd \(m=2k+1\) and minimum total count, the sharp asymptotic fraction of long reports that must stay is \((k-1)/(2k-1)\), versus \(1/2\) at even \(m\). The finite formula gives the endpoint rounding as well.

## A block obstruction using the last window

The omitted-path characterization implies a fixed window has at most two sites from any one path. The total deficit from two per path in the window is exactly \(c=2p-m\), so at most \(c\) paths are represented by a singleton.

Take any \(a\le d\) consecutive potential starts of long omissions, with \(j\) actual long omissions starting there. Those \(j\) starts are on different paths, since an omitted edge joins consecutive vertices of its own path and has length \(m-1>a\). Observe the window beginning at the *last* potential start of the block. All \(j\) right endpoints lie in the terminal \(a\) ranks of this window. For at least \(j-c\) of their paths, this window must contain a second occurrence. It can come from at most one retained start (the last one), otherwise it must follow its own long edge's endpoint. Those extra occurrences therefore occupy the \(a-j\) unoccupied ranks of the same terminal strip. Consequently \(j-c\le1+a-j\), giving
\[
 j\le\min(a,\lfloor(a+1+c)/2\rfloor).
\]
Partitioning all \(L\) candidate starts into \(u\) blocks of length \(d\) and the final block proves the formula's upper bound for \(p\le m-1\). For larger \(p\), the total omission count \(N-p\) is already the desired bound.

## A periodic gap map attains every bound

For \(\lceil m/2\rceil\le p\le m-1\), set \(z=m-1-p\) and repeat the length-\(d\) binary word
\[
 s=1^{\,c}(10)^z,\qquad c=2p-m.
\]
It contains \(p-1\) ones and no cyclic consecutive zeros (including the degenerate constant word). On all integer ranks make an omitted directed edge
\[
 i\longrightarrow i+1+d\,s_i .
\]
On each residue class modulo \(d\), this is a translation bijection onto the next residue class. Every site has one predecessor and successor. The edges cross each cut of the full integer line in a constant number, because moving the cut across a site removes one incoming and adds one outgoing edge. Averaging over a period counts their total length divided by \(d\), equal to \(1+\sum s_i=p\). Thus there are exactly \(p\) increasing bi-infinite paths. All gaps are at most \(m-1\), so every \(m\)-window meets each path, and any two consecutive gaps sum to at least \(m\), because two successive unit gaps would require consecutive zeros. Therefore no window meets a path three times. Restrict to the finite interval without adding edges: all \(p\) paths survive and give a feasible missing set with \(N-p\) edges. The initial \(r\) entries of the displayed word have exactly \(\min(r,\lfloor(r+1+c)/2\rfloor)\) ones, so the long omissions attain the upper bound block by block. If \(p>m-1\), start with all length-\(m-1\) omissions and drop any \(p-(m-1)\) of those edges; every remaining omission is long.

## Finite replay

The direct search below optimizes over all legal missing sets in twelve small crossing systems and compares all 55 feasible path counts.

~~~js
let checks=0;
for(let m=4;m<=7;m++)for(let n=m;n<=m+3;n++){
 const E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n&&j-i<m;j++)E.push([i,j]);
 if(E.length>26)continue;
 const C=E.map(([i,j],a)=>{
  let z=0;for(let b=0;b<a;b++){
   const [u,v]=E[b];
   if((i===u||i===v||j===u||j===v)&&Math.max(j,v)-Math.min(i,u)<m)z|=1<<b;
  }return z;
 });
 const J=Array(n+1).fill(-Infinity);
 function scan(i,s,k,o){
  if(i===E.length){J[n-k]=Math.max(J[n-k],o);return;}
  scan(i+1,s,k,o);
  if(!(s&C[i]))scan(i+1,s|1<<i,k+1,o+Number(E[i][1]-E[i][0]===m-1));
 }
 scan(0,0,0,0);
 const L=n-m+1,d=m-2,r=L%d,u=Math.floor(L/d);
 for(let p=Math.ceil(m/2);p<=n;p++){
  const pred=p>m-1?n-p:u*(p-1)+Math.min(r,Math.floor((r+1+2*p-m)/2));
  if(J[p]!==pred)throw Error("frontier");checks++;
 }
}
if(checks!==55)throw Error("coverage");
~~~
