# The exact repeated-arc distance budget for a two-layer Rule 30 border

Assume the ordered degree parity syndrome is known exactly, as in [the lean tournament border code](hardy_rule30_lean_degree_parity_border_code_20261211.md). We count fixed individual arc queries, with repetitions allowed. A difference between arbitrary legal boards is a vector in the binary cycle space of the missing-edge graph. Giving edge \(e\) its query multiplicity \(w_e\) makes transcript distance the minimum weighted simple cycle length, as in [Cauchy's arc-probe paper](https://github.com/eliottcassidy2000/math/commit/983c08a066e00bd00e411c4eae2289a1453a5e64). This is not a lower bound on a single deterministic Rule 30 trajectory, or on diagonal XOR probes.

For two skipped stages, take old side length \(m=q-2\ge1\). The graph has two arms \(K_{m,2}\), or \(K_{2,m}\) on the other shore, and one central \(2\times2\) square. The exact minimum for required distance \(d\) is
\[
 B(1)=2m+1,\qquad
 B(2t)=2t(m+1)\quad(t\ge1),\qquad
 B(2t+1)=2m(t+1)+2t\quad(t\ge1).
\]
In particular **\(6m+4\) queries correct two bad arc replies**, while \(4m+2\) correct one. If \(m=0\) the graph is a single 4-cycle and the answer is \(d\). For an \(s\)-stage thin border with long old side \(m\ge\binom{s}{2}\), a separate argument below also pins down the first two-error order up to \(4s-1\) queries.

## Lower bound from the central square and the arm sums

Let \(C\) be the total query weight on the central square, so \(C\ge d\). In the first arm write \(x_i\) for the sums of its two edges at each old vertex, and in the other arm write \(y_i\) for the analogous sums. Two old vertices in an arm give a 4-cycle, so \(x_i+x_j\ge d\) and \(y_i+y_j\ge d\) for distinct indices. Pairing an old vertex with either central row means \(x_i+r\ge d\) for each central row sum \(r\); similarly \(y_i+c\ge d\) for both central column sums \(c\).

For \(m\ge2\) and \(d=2t\), add the within-arm constraints to get sum at least \(mt\) per arm and hence weight at least \(2t(m+1)\). For \(d=2t+1\), either all arm sums are at least \(t+1\), or its minimum is \(t-j\) and every other sum is at least \(t+1+j\). The arm total is therefore at least \(m(t+1)-1\). If \(C\ge2t+2\) this already gives the stated answer; if \(C=2t+1\), some central row and some central column have sum at most \(t\), forcing **every** arm entry sum to be at least \(t+1\), which gives a strictly stronger bound. For \(m=1\), the center gives total at least \(C+2\max(0,d-\lfloor C/2\rfloor)\ge2d\), exactly both formulas at \(m=1\). For \(d=1\) the unread complement must be a forest, giving the cycle-space dimension \(2m+1\).

## A repeated bank attaining the bound

For even \(d=2t\), each arm entry sum and each central row and column sum is \(t\); split them as evenly as possible. For odd \(d=2t+1\), use central row and column sums \(t+1\), and give **one** old vertex in each arm a sum \(t\), the others \(t+1\); again split evenly. A central matrix with equal row/column sums \(h\) is obtained by placing \(\lceil h/2\rceil\) on one diagonal and \(\lfloor h/2\rfloor\) on the other. These choices meet every 4-cycle constraint. Longer cycles have at least six edges, so \(6\lfloor t/2\rfloor\ge d\) suffices except for \(d=2,3,7\).

For \(d=2\), take the central zero edges off-diagonal, place all zero arm edges at the first new row/column on their respective shores. The unread edges then form two induced tree components; no single read can close a cycle after contraction. For \(d=3\), only the two exceptional old vertices can supply a zero, one each. Any cycle of length at least six still has weight at least four. For \(d=7\), the central and ordinary-arm edges have weight two, and there are only two edges of weight one, so every cycle of length at least six has weight at least ten. For \(d=1\), read once outside a spanning tree. This supplies the entire budget, not just a lower bound from short checks.

## Long thin \(s\)-stage borders, two bad replies

For \(s\ge2\) and \(m\ge\binom s2\), the \(C_4\)-free extremal count inside the missing-edge graph is **\(2m+s^2\)**. To see this, fix its central \(s\times s\) subgraph with \(z\) edges. Each pair of new columns occurs in at most one selected row among new and old rows. Thus the old-row arm has at most
\[
 m+\binom{s}{2}-\sum_{\text{new rows }r}\binom{d_r}{2}
\]
edges (using \(d\le1+\binom d2\)). The other arm has the symmetric bound with new column degrees. Since \(z-\sum_r\binom{d_r}{2}\le s\), adding the central edges proves the claim. Attain it with a central matching, one old degree-two vertex per pair of new vertices on the opposite shore, and any remaining old vertices of degree one, on each side. A 4-cycle with both an old row and old column would need a forbidden old-square edge, so there is no further condition.

For distance five, let \(L\) count edges of weight at most one, \(Z\) those of weight zero, and \(H=\sum_e(w_e-2)_+\). The budget is \(2E-L-Z+H\), with \(L\le2m+s^2\) and unread edges forming a forest. In an arm, call an old vertex clean when none of its edges have weight greater than 2. If there are at least two clean old vertices, **every** old vertex has at most one unread edge (two unread edges plus another clean old vertex give a 4-cycle of weight at most four). Two clean old vertices cannot both have an unread edge, whether at the same new neighbor or distinct ones: again use a 4-cycle. Thus unread edges minus excess \(H\) in this arm is at most one. If there are at most one clean old vertex, the arm's excess is at least \(m-1\), while a forest in the arm has at most \(m+s-1\) edges. The difference is at most \(s\) in either case. The center contributes at most \(2s-1\) unread edges because it too is a forest. Consequently, with \(E=2ms+s^2\),
\[
 2E-(2m+s^2)-(4s-1)
   \le B(5) \le 2E-(2m+s^2).
\]
The upper bank reads the extremal graph once and its complement twice. For fixed skip \(s\), the order is therefore \( (4s-2)m+s^2+O(s)\), and the width-two result above gives the exact constant there. The remaining question is the exact additive saving, if any, for wider skips.

The replay enumerates central weights for the exact two-layer lower bound and all simple cycles of the constructed boards in 75 cases.

~~~js
let cases=0,cycles=0;
function bank(m,d){
 const q=m+2,t=d>>1,odd=d&1,W=Array.from({length:q},()=>Array(q).fill(-1));
 const [a,b]=[m,m+1];
 function nums(n){return [n>>1,n-(n>>1)];}
 for(let i=0;i<m;i++){
   const [u,v]=nums(t+(odd&&i>0?1:0));
   W[i][a]=u;W[i][b]=v;W[a][i]=u;W[b][i]=v;
 }
 const [u,v]=nums(t+odd);
 W[a][a]=v;W[a][b]=u;W[b][a]=u;W[b][b]=v;
 return W;
}
function mins4(m,d){
 function opt(N,A){if(N===1)return A;let s=Infinity;for(let x=A;x<=d;x++)s=Math.min(s,x+(N-1)*Math.max(x,d-x));return s;}
 let z=Infinity;
 for(let a=0;a<=d;a++)for(let b=0;b<=d;b++)for(let c=0;c<=d;c++)for(let e=0;e<=d;e++){
  const T=a+b+c+e;if(T<d)continue;
  const x=Math.max(0,d-Math.min(a+b,c+e)),y=Math.max(0,d-Math.min(a+c,b+e));
  z=Math.min(z,T+opt(m,x)+opt(m,y));
 }
 return z;
}
for(let m=1;m<=5;m++)for(let d=2;d<=16;d++){
 const W=bank(m,d),q=W.length,B=Array.from({length:2*q},()=>[]);
 let total=0;
 for(let i=0;i<q;i++)for(let j=0;j<q;j++)if(W[i][j]>=0){B[i].push([q+j,W[i][j]]);B[q+j].push([i,W[i][j]]);total+=W[i][j];}
 function visit(v,start,mask,w,len){
  for(const [u,k]of B[v]){
   if(u===start&&len>=4){if(w+k<d)throw Error("light cycle");cycles++;}
   if(u>start&&!(mask>>u&1))visit(u,start,mask|(1<<u),w+k,len+1);
  }
 }
 for(let i=0;i<2*q;i++)visit(i,i,1<<i,0,1);
 const want=(d&1)?(d-1)*(m+1)+2*m:d*(m+1);
 if(total!==want||mins4(m,d)!==want)throw Error("optimum");
 cases++;
}
text({cases,cycles});
~~~
