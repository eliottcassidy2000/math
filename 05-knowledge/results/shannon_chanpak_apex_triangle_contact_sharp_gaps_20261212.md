# Exact multi-triangle contact cuts: one apex has large arithmetic gaps

This extends the [six-site Latin contact theorem](./chanpak_second_gap_latin_switch_and_parallel_tests_20261209.md) to an arbitrary ordered bank of directed triangles. It gives an exact integer obstruction, not eventual Chan–Pak coverage.

Join \(k\) disjoint directed triangles \(C_1,\ldots,C_k\) ordinally (all inter-block arcs forward). Add a marked apex \(v\) with **arbitrary** directions to the \(3k\) sites. Let \(r_i\in\{0,1,2,3\}\) count apex wins on triangle \(i\), and put \(w_j=9\cdot4^{j-1}+\mathbf1_{j=1}\) for \(j\ge1\). Then, for \(k\ge2\),
\[
 H=3^{k-2}\left(9+6\sum_i\mathbf1_{0<r_i<3}
      +\sum_{i<j} r_i(3-r_j)w_{j-i}\right).
\]
This formula accepts every marked port choice; different choices of the same cardinalities give the same Hamilton-path count. For \(k\ge3\) no two consecutive odd integers are in this sector, even when \(k\) varies: every such value is divisible by 3.

To prove it, use the Grinberg–Stanley packing formula from the cited six-site note. Without the apex passes the baseline \(3^k\). All other packings have a unique odd cycle through the apex. If it stays on one triangle there is one eligible directed edge from the outgoing to incoming apex shore exactly when \(r=1,2\); its weight is \(2\cdot3^{k-1}\). If it starts in block \(i\) and ends in block \(j>i\), the intervening directed path has even vertex count. A fixed starting or ending port on a directed triangle gives one path at each positive size \(1,2,3\); a touched intermediate block gives three paths at each positive size, while an untouched block contributes 3 for the residual packings. Thus the even-path ledger with \(d=j-i-1\) intermediate triangles is the even-degree part of
\[
 r_i(3-r_j)(x+x^2+x^3)^2[3(1+x+x^2+x^3)]^d .
\]
Evaluate at \(1,-1\), multiply by 2 for the apex cycle and by \(3^{k-d-2}\) for the outside triangles, and obtain the formula.

## Exact first two strong values

The board is strong iff \(r_1>0,\ r_k<3\): the apex must reach the first triangle and be reachable from the last, and those conditions produce all routes. Let \(F=H/3^{k-2}\), \(W(L)=\sum_{j=1}^{L}w_j\) with \(W(0)=0\), and write \(k-2=L+R,\ |L-R|\le1\). The minimum is
\[
 F_{\min}=21+w_{k-1}+3W(L)+3W(R).
\]
The **next distinct** strong value is \(F_{\min}+\Delta_k\), where
\[
 \Delta_2=10;\qquad
 \Delta_k=6\ (k\text{ odd});\qquad
 \Delta_{2m+2}=6+w_{m+1}-w_m\ (m\ge1).
\]
Multiply these normalized gaps by \(3^{k-2}\) to obtain actual integer gaps.

First normalize the endpoints to \(r_1=1,r_k=2\): doing so can lose the local surcharge 6 only in favor of a larger pair-term change. More precisely, any different endpoint alone costs at least \(\min(w_{k-1},2w_{k-1}-6)=w_{k-1}\) over the normalized board; for \(k\ge3\) this exceeds the specified gap. At \(k=2\) the two endpoints give the displayed two values by a direct check.

For the internal slots, their cost excluding the local surcharge is multiaffine. Randomly round each \(r_i\) independently to 0 or 3 with mean \(r_i\). Then \(F\) is the average of the rounded costs, plus 6 for each partial slot. In a rounded board an adjacent inversion \(3,0\) strictly improves on swapping to \(0,3\): the pair itself saves \(9w_1\), and all other contributions are nonincreasing because \(w_j\) is increasing. The endpoint terms add savings of at least \(3(w_{j+1}-w_j)+3(w_{k-1-j}-w_{k-2-j})\) for an inversion at zero-based positions \(j,j+1\). Thus minimizers are \(L\) zeros then \(R\) threes, with \(L,R\) as balanced as possible since \(w_j\) increases. Their cost is exactly the formula.

For even \(k=2m+2\), the rounded minimum is unique. The next best sorted cut is worse by \(G=3(w_{m+1}-w_m)\). A rounded inversion is worse by more than \(G\), since \(j+(k-2-j)=2m\) makes one endpoint saving at least \(G\), since the differences of \(w_j\) increase. A partial slot has probability at least \(1/3\) of disagreeing with the unique minimizing board under rounding, so costs at least \(6+G/3\). Replacing just one central slot by the partial direction with probability \(1/3\) of shifting the cut attains equality. For odd \(k\) the two minimizing cuts differ in one central slot, which can instead be partial at cost 6. Every other partial option costs at least 6, and a nonminimal rounded option costs more: any inversion saves at least \(9w_1\); if nonoptimal threshold lengths exist, the first step away from the minimizing splits saves at least \(3(w_2-w_1)>6\). This proves the next values.

## One backward contact without an apex

For the same ordered \(k\)-triangle bank, instead reverse a single cross arc from a later triangle back to an earlier one, spanning \(d\) whole intermediate triangles. The count is
\[
 H=3^k+3^{k-d-2}(9\cdot12^d-\mathbf1_{d=0}).
\]
Every new mixed cycle uses this marked arc, so at most one occurs in a packing. The remaining path is now odd in vertex count, and the port-to-port polynomial is the previous one with \(r_i(3-r_j)\) replaced by 1. Its odd-degree evaluation subtracts rather than adds the term at \(-1\). The unavailable two-vertex path along the reversed edge would have even size and does not enter the calculation. It recovers the six-vertex value 17 and gives 135 on three triangles when the arc bridges both blocks. This comparison underscores that a route spanning three blocks is not captured by independent six-site matched supports.

## Exact replay

The following independently counts Hamilton paths by endpoint-subset DP on every apex shore profile through four triangles (the directed 3-cycle acts transitively on one- and two-element shores). It also checks the first two normalized strong values for \(2\le k\le9\).

~~~js
function H(k, r){
 const n=3*k+1,A=Array(n).fill(0),v=n-1;
 for(let i=0;i<v;i++)for(let j=0;j<v;j++){
  let b=i/3|0,c=j/3|0;
  if(b<c||(b===c&&(j-i+3)%3===1))A[i]|=1<<j;
 }
 for(let i=0;i<v;i++)if(i%3<r[i/3|0]) A[v]|=1<<i;else A[i]|=1<<v;
 const N=1<<n,D=new Float64Array(n*N);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(D[m*n+i]){
  for(let f=A[i]&~m;f;f&=f-1){let bit=f&-f,j=31-Math.clz32(bit);D[(m|bit)*n+j]+=D[m*n+i];}
 }
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
const w=j=>9*4**(j-1)+Number(j===1);
for(let k=2;k<=9;k++){
 let low=Infinity,second=Infinity;
 for(let t=0;t<4**k;t++){
  let r=Array.from({length:k},(_,j)=>(t>>2*j)&3);
  let F=9+6*r.filter(x=>x===1||x===2).length;
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)F+=r[i]*(3-r[j])*w(j-i);
  if(k<=4&&H(k,r)!==3**(k-2)*F)throw Error("Hamilton DP");
  if(r[0]&&r.at(-1)!==3){if(F<low){second=low;low=F}else if(F>low&&F<second)second=F;}
 }
 const L=(k-2)>>1,R=k-2-L,W=q=>Array.from({length:q},(_,i)=>w(i+1)).reduce((a,b)=>a+b,0);
 if(low!==21+w(k-1)+3*W(L)+3*W(R) || second-low!==(k===2?10:k%2?6:6+w(L+1)-w(L)))throw Error("strong gap");
}
~~~
