# A minimal unequal-packet Laplacian seam on twelve vertices

Euler's heterogeneous triangular seam gives cospectral children with different numbers of internal correction packets. The packet equality is equivalently a **finite integer-address circulation**. This gives a smaller strong example: child sizes \(1,4,7\) with packet counts \(0,1,2\). The two seam orientations have the same outgoing Laplacian, scores and every spanning ordered path-cover count, but are neither isomorphic nor converses. Twelve is minimal in the distinct-size triangular seam family of ordinal \(C_3\)-and-singleton packets with unequal counts. More generally packet counts \((0,1,k)\) for \(k\ge2\) have exact minimal order \(3k+6\) in that family.

This continues [Hadamard's full-spectrum collision](https://github.com/eliottcassidy2000/math/commit/450f86f4eb8e554b7a70b0a889eb7c9ff988f7e7) and the seminar's Laurent-polynomial inverse test. It is not a minimum over arbitrary strong cospectral tournaments.

## The address circulation

Let the child sizes be \(a<b<c\), and take the forward quotient \(A\to B\to C\to A\). Within each child use an ordinal join of singletons and directed triangles. At a triangle whose trailing suffix has \(r\) vertices, replacing three transitive singletons by \(C_3\) modifies an internal spectral packet at address \(r\): exchange the two real eigenvalues at \(r+1,r+2\) for \(r+3/2\pm i\sqrt3/2\). The zero eigenvalue of that block remains in the spectrum. The score correction replaces one occurrence each at \(r,r+1,r+2\) by three occurrences at \(r+1\). Both claims follow by triangular blocking within the child.

A packet is shifted by the total outgoing size of its child. Compare its forward address to its reversed address; it contributes one directed edge
\[
 A:\ b+r\longrightarrow c+r,\qquad
 B:\ c+r\longrightarrow a+r,\qquad
 C:\ a+r\longrightarrow b+r.
\]
The permissible internal suffixes in a child of order \(n\) are positions in \([0,n-3]\) separated by at least three, and every such choice can be filled with singletons. The address multisets agree exactly if the edges form a circulation. This is also necessary for full Laplacian cospectrality in this family, because the nonreal packet eigenvalues record their distinct integer addresses, and the baseline and quotient do not obscure them.

For clarity, the Laplacian preserves the space of vectors constant on each child. Its three-dimensional restriction has characteristic polynomial \((x-a)(x-b)(x-c)+abc\) in either outer orientation. On the quotient, each child's spectrum with one zero removed is shifted by its outgoing size. In the all-transitive baseline the internal shifted ranges are \(\{\mathrm{outgoing}+j:1\le j<n\}\); equality of the combined ranges follows from the identical outgoing-size multiset and identical pair-sum multiset. Equivalently the range polynomial is \((X^{\mathrm{outgoing}+1}-X^{\mathrm{outgoing}+n})/(1-X)\). The baseline for scores works with \(0\le j<n\) instead and obeys the same comparison.

## One down edge can close any number of up edges

Set \(b=a+d,c=a+kd\), with \(a\ge1,d\ge3,k\ge2\). Give \(A\) no packet, \(B\) one packet at suffix \(r\), and \(C\) packets at suffixes \(r,r+d,\dots,r+(k-1)d\), for \(0\le r\le b-3\). The \(C\) edges make the increasing path from \(a+r\) to \(c+r\), and the \(B\) edge closes it. This proves exact simultaneous packet equality. Conversely, for packet counts \((0,1,k)\) any circulation must be this pattern: the sole negative edge closes all positive edges in one cycle (there is no increasing cycle). The step is \(d=b-a\), so \(c-a=kd\), and the internal spacing requires \(d\ge3\). Thus the order is at least \(3+(k+1)3=3k+6\), attained by \(a=1,d=3,r=0\).

For a smaller example with some other unequal packet counts, note that below order 12 the smallest child must have \(a<3\), hence no packet. Balance of total displacement then forces \(k_C>k_B\ge1\), where \(k_i\) are packet counts. Below 12 both remaining sizes are too small for \(k_C\ge3\) or \(k_B\ge2\), so the only possible counts are \((0,1,2)\), already excluded by the exact lower bound above. This also gives a quick minimum argument independent of enumeration.

## The twelve-vertex witness and checks

The minimum children are \(\mathrm{Tr}_1,\mathrm{Tr}_1\to C_3,\mathrm{Tr}_1\to C_3\to C_3\). The packet addresses are \(1,4,7\) in either orientation. The two boards are strong because traversal around the quotient connects any pair of different children, and can also return to any vertex of the same child. Their maximal proper modules are exactly the children: if a module meets two, it must contain the third (which otherwise sees those two differently), and once it meets all three it cannot omit any vertex. The sizes distinguish the modules, so the opposite triangle orientations cannot be isomorphic. An isomorphism to the converse would require each child to be self-converse, which fails for the order-four child because it has a source but no sink.

For ordered covers, reverse the sequence of child labels of the runs **inside each path**, but transfer each directed run intact into its corresponding reversed slot, without reversing its internal vertex order. The arcs across runs work in the reversed quotient, and the internal arcs are unchanged. This is an involutive bijection, including paths consisting of a single run. The Hamiltonian count is 5913 on both boards. Their common score multiset is \((2,2,2,4,5,5,5,7,8,8,8,10)\).

The following independently computes the full Laplacian polynomial by integer trace recursion and all twelve path-cover totals by subset recurrence. It uses exact integers throughout.

~~~js

function board(rev){
 const parts=[[1],[1,3],[1,3,3]], sizes=[1,4,7],n=12;const starts=[0,1,5];
 const A=Array.from({length:n},()=>Array(n).fill(0));
 function put(x,y){A[x][y]=1;}
 for(let h=0;h<3;h++){
  let k=starts[h];
  for(const s of parts[h]){
   for(let j=starts[h];j<k;j++)for(let i=0;i<s;i++)put(j,k+i);
   if(s===3){put(k,k+1);put(k+1,k+2);put(k+2,k);}
   k+=s;
  }
  const z=(h+(rev?2:1))%3;
  for(let i=0;i<sizes[h];i++)for(let j=0;j<sizes[z];j++)put(starts[h]+i,starts[z]+j);
 }
 return A;
}
const mul=(A,B)=>A.map(x=>B[0].map((_,j)=>x.reduce((s,v,i)=>s+v*B[i][j],0n)));
function stats(A){
 const n=A.length,d=A.map(row=>row.reduce((a,b)=>a+b,0)),L=A.map((row,i)=>row.map((x,j)=>BigInt(i===j?d[i]:-x)));
 let B=A.map((row,i)=>row.map((_,j)=>BigInt(i===j))), coeff=[1n];
 for(let j=1;j<=n;j++){B=mul(L,B);const c=-B.reduce((a,row,i)=>a+row[i],0n)/BigInt(j);coeff.push(c);for(let i=0;i<n;i++)B[i][i]+=c;}
 const N=1<<n,dp=Array.from({length:N},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1n;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(dp[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&A[i][j])dp[m|1<<j][j]+=dp[m][i];
 const h=dp.map(x=>x.reduce((a,b)=>a+b,0n)),H=[];
 let prev=Array(N).fill(0n);prev[0]=1n;
 for(let j=1;j<=n;j++){
  let next=Array(N).fill(0n);
  for(let m=1;m<N;m++)for(let z=m;z;z=(z-1)&m)if(prev[m^z])next[m]+=h[z]*prev[m^z];
  H.push(next[N-1]);prev=next;
 }
 return {d:d.sort((a,b)=>a-b),coeff:coeff.map(String),H:H.map(String)};
}
const A=stats(board(false)), B=stats(board(true));
if(JSON.stringify(A)!==JSON.stringify(B)||A.H[0]!=="5913"||String(A.d)!=="2,2,2,4,5,5,5,7,8,8,8,10")throw Error("collision");
if(String(A.coeff)!=="1,-66,1956,-34347,396882,-3166920,17796027,-70380990,191895084,-343519705,363707022,-172983720,0")throw Error("polynomial");
console.log(A);
~~~
