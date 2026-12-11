# Exact distances in the full Rule 30 diamond shell

The [marked temporal-diamond construction](lagrange_rule30_diamond_time_derivative_and_exact_growth_20261211.md) has an exact coding distance, not only a readout. Fix an old cone board with \(m\) vertices, including its two rim vertices, and vary the \(v=m-2\) interior bits of the next row while keeping both rim bits fixed at one. Let a full shell reading retain *all* diamonds containing one specified new endpoint, or all diamonds containing either new endpoint. The minimum distances are exactly **\(v\)** and **\(2v\)**, respectively. In particular the [parallel quadratic bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796962995758209) attains the best possible worst-case distance of the full single-endpoint shell. The full code and the distance formula apply to arbitrary boundary-one histories, not only the Rule 30 trajectory. The previous board and rim marks are supplied.

## Exact pairwise distance

Compare two assignments of new row signs \(s,s'\), and let \(D\) be the set of old vertices whose signs differ. Switch the old board by \(s\) and read degrees in this switched tournament. For a vertex \(a\) and a set \(V\) not containing it, let \(d_V^+(a),d_V^-(a)\) count its out- and in-neighbors in \(V\). Then the distance in the one-endpoint reading is
\[
\sum_{a\in D}d^+_{\bar D}(a)d^-_{\bar D}(a)
+\sum_{a\in\bar D}d^+_D(a)d^-_D(a).
\]
Indeed with the new endpoint normalized to a source or sink, a recorded diamond is exactly a cyclic old triple. A triple changes cyclic status only when its intersection with \(D\) has size one or two. In those cases the switch is equivalent, on the triple, to switching its unique exceptional vertex \(a\) on the smaller side of the cut. When its two arcs to the others both point in or both point out, both versions are transitive. When they are opposite, exactly one version is cyclic. This gives the displayed sum, with no double-counting since each affected triple has a unique exceptional vertex.

The other new endpoint gives the same list of cyclic triples. A four-set with both new endpoints never contributes: the two equal cross-product terms in the sign Pfaffian cancel. Thus the two-endpoint distance is twice the displayed expression.

## Sharp bound and recovery tradeoff

The two fixed rim vertices are outside \(D\), and they have opposed arcs to every differing vertex even after switching by \(s\). Thus for each \(a\in D\) the first product is at least \(|\bar D|-1\). For \(1\le |D|\le m-2\),
\[
D_{\rm Ham}\ \ge\ |D|(m-|D|-1)\ \ge\ m-2 ,
\]
since the concave quadratic has value \(m-2\) at both ends of that range. Sharpness holds for every fixed old board: choose one interior vertex \(a\), prescribe the other interior signs so all its arcs to them point the same way, and compare with the row obtained by flipping just \(a\). Its two rim arcs still oppose, so the first product is exactly \(m-2\), and the entire second sum is zero.

Consequently **no subset of all shell probes can guarantee more than \(v-1\) adversarial corrections**, even if it uses both new endpoints. The parallel \(v^2\)-probe construction and its independent copy on the other endpoint attain that bound: for each target position their two sets of \(v\) path-parity votes use disjoint physical measurements, so a majority over \(2v\) votes tolerates \(v-1\) bad probes. This statement is conditional on the previous board and concerns errors in the new shell. It says nothing about identifying birth pairs in a bare infinite diamond hypergraph.

## Exact replay

The direct cyclic-triple test checks the distance formula and the minima for all 8,653 distinct row pairs on the first four old Rule 30 boards, allowing every boundary-one assignment as the new row.

~~~js

let A=[[0,1,1],[-1,0,1],[-1,-1,0]],old=[1],tests=0,minima=[];
function cyc(A,i,j,k,s){const x=A[i][j]*s[i]*s[j],y=A[j][k]*s[j]*s[k],z=A[k][i]*s[k]*s[i];return x===y&&y===z;}
for(let t=1;t<=4;t++){
 const m=A.length;
 const signs=Array.from({length:2**(m-2)},(_,w)=>Array.from({length:m},(_,i)=>i===0||i===m-1?1:(w>>(i-1)&1)?1:-1));
 const C=signs.map(s=>{const a=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)a.push(cyc(A,i,j,k,s));return a;});
 let min=Infinity;
 for(let a=0;a<signs.length;a++)for(let b=0;b<a;b++){
   const s=signs[a],r=signs[b],D=s.map((z,i)=>z!==r[i]);let predicted=0;
   for(let i=0;i<m;i++){let p=0,n=0;for(let j=0;j<m;j++)if(D[i]!==D[j]){if(s[i]*s[j]*A[i][j]===1)p++;else n++;}predicted+=p*n;}
   const d=C[a].reduce((z,x,i)=>z+Number(x!==C[b][i]),0);
   if(d!==predicted)throw Error([t,a,b,d,predicted]);
   min=Math.min(min,d);tests++;
 }
 if(min!==m-2)throw Error("minimum");
 minima.push(min);
 const w=old;old=Array.from({length:w.length+2},(_,i)=>(w[i-2]||0)^((w[i-1]||0)|(w[i]||0)));
 const B=Array.from({length:m+2},()=>Array(m+2).fill(0));B[0][m+1]=1;B[m+1][0]=-1;
 for(let i=0;i<m;i++){
  for(let j=0;j<m;j++)B[i+1][j+1]=A[i][j];
  B[0][i+1]=B[i+1][m+1]=2*old[i]-1;B[i+1][0]=B[m+1][i+1]=1-2*old[i];
 }
 A=B;
}
if(minima.join()!=="1,3,5,7"||tests!==8653)throw Error([minima,tests]);

~~~
