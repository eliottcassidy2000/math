# Character cancellation more than doubles the logged independent mixed-cubic menu

For the finite-field image \(V\) of
\[
 (x,y,z)\longmapsto(x+y+z,\ x^2+y^2+z^2,\ x^3+y^3)
\]
let \(U_m\) be the fraction missed by all translates \(V+(0,0,2j)\), \(0\le j<m\). In the logarithmic range from [Shannon's independent wreath monodromy theorem](./shannon_erdos1192_mixed_cubic_translates_joint_wreath_20261212.md), the error sharpens to
\[
 U_m=(29/48)^m+
 O\!\left(\frac{m(158/48)^m}{\sqrt p}+\frac{m^2}{p}\right).
\]
Consequently the miss fraction is asymptotic to the independent prediction uniformly for
\[
 m\le\left(\frac{1}{2\log(158/29)}-\epsilon\right)\log p.
\]
The cutoff coefficient is **0.294933…**, versus **0.129158…** when bounding every conjugacy class separately. This is not full coverage and does not prove an integer basis or [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

The technical idea is the [Littlewood character norm of a class function](https://arxiv.org/abs/1308.1022), applied here using finite-field tame trace estimates, not the number-field hypotheses of that paper. The motivating archive pattern is retaining the signed read before estimating (as with the [two-tiling Pfaffian–Walsh read](https://github.com/eliottcassidy2000/math/commit/d4ac884bab1f5d5a2a1fedb5f867c0e1b556a508)); a triangle inequality at the wrong layer misses cancellation.

## One miss indicator has character cost 158/48

Write \(W=(C_2)^3\rtimes S_3\) as the signed permutation matrices on three coordinates, acting on the four unoriented body diagonals of the cube. This action gives \(W/\{I,-I\}\cong S_4\): the action kernel consists just of scalar sign matrices, and the image has order 24. The determinant \(\delta\) is −1 on −I, so \(W\cong S_4\times C_2\), with the second coordinate recorded by \(\delta\). An element misses its chart exactly if no fixed coordinate of the underlying \(S_3\) action has sign +1.

Let f be that indicator. In \(S_4\) class order \(1^4,211,22,31,4\), the counts of miss elements by determinant \(+,-\) are
\[
 (0,1),\ (6,0),\ (0,0),\ (8,8),\ (0,6).
\]
For the five \(S_4\) characters \(1,\mathrm{sgn},\mathrm{std},\mathrm{std}\otimes\mathrm{sgn},2\) (dimensions \(1,1,3,3,2\)), multiply each class total by its character and divide by 48. The coefficients with and without determinant twist are exactly:
\[
\begin{array}{c|rr}
 &48\,\widehat f(\chi)&48\,\widehat f(\chi\delta)\\ \hline
1&29&-1\\
\mathrm{sgn}&5&-1\\
\mathrm{std}&3&9\\
\mathrm{std}\otimes\mathrm{sgn}&3&-15\\
2&-14&-2
\end{array}
\]
In particular the trivial mean is 29/48. The sum of absolute coefficients times character dimensions is \(158/48\). This norm is *exactly multiplicative* on tensor products, by the classification of irreducibles of a direct product. The m-menu miss function \(f^{\otimes m}\) thus has norm \((158/48)^m\).

## Transfer the signed read before taking absolute values

On a good slice in Shannon's theorem the geometric and arithmetic groups are both \(W^m\), and the cover is tame, branched at O(m) points including infinity. For any nontrivial irreducible character χ of that product, use its finite-monodromy lisse sheaf on the unramified base. The rank is \(r_\chi=\chi(1)\); \(H_c^0=H_c^2=0\), since the base is open and the geometric representation has no invariant quotient. The Grothendieck–Ogg–Shafarevich formula bounds the dimension of \(H_c^1\) by \(O(mr_\chi)\) (all Swan terms vanish), and the trace formula and Deligne's weights bound its complete character sum by \(O(mr_\chi\sqrt p)\). These are the standard [finite-field trace and conductor estimates](https://www.ams.org/tran/2019-371-07/S0002-9947-2018-07333-0/S0002-9947-2018-07333-0.pdf#page=8), here linear in rank because the ramification is tame. Purity of the sheaf is immediate from finite monodromy. The trivial character gives the exact unramified point count.

Now sum against the character coefficients, using the \(m\)-fold norm, and divide by p. Missing branch values and the good-slice hypotheses together cost \(O(m^2/p)\) globally by the earlier monodromy result. Dividing by \((29/48)^m\) leaves \(O(m(158/29)^m/\sqrt p+m^2(48/29)^m/p)\), which tends to zero uniformly in the stated range. No assumption of independence at the discarded slices, or any claim beyond the proven range, enters the estimate.

## Exact character check

Enumerate the 48 signed matrices, their induced permutations of the diagonal marks, and both determinant twists. All reported character numerators are exact integers.

```js
const perms=A=>A.length?A.flatMap((v,i)=>perms(A.filter((_,j)=>i!==j)).map(B=>[v,...B])):[[]];
const even=P=>P.reduce((s,x,i)=>s+P.slice(0,i).filter(y=>y>x).length,0)%2===0;
const dirs=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const table=[["1",[1,1,1,1,1]],["sign",[1,-1,1,1,-1]],["std",[3,1,-1,0,-1]],["std_sign",[3,-1,-1,0,1]],["two",[2,0,2,-1,0]]];
const types=["1111","112","22","13","4"],count=Array.from({length:5},()=>[0,0]),sum=table.map(()=>[0,0]);
for(const P of perms([0,1,2]))for(let b=0;b<8;b++){
 const signs=[0,1,2].map(i=>b>>i&1?-1:1);
 const det=(even(P)?1:-1)*signs.reduce((a,b)=>a*b,1);
 const miss=P.every((j,i)=>i!==j||signs[i]===-1);
 const a=dirs.map(v=>{const w=P.map((j,i)=>signs[i]*v[j]);const x=w.map(y=>y*w[0]).join();return dirs.findIndex(v=>v.join()===x);});
 const seen=[],lengths=[];
 for(let i=0;i<4;i++)if(!seen[i]){let c=0,j=i;do{seen[j]=true;c++;j=a[j];}while(j!==i);lengths.push(c);}
 const t=types.indexOf(lengths.sort().join(""));
 if(miss){count[t][det===1?0:1]++;table.forEach(([,row],i)=>{sum[i][0]+=row[t];sum[i][1]+=det*row[t];});}
}
const numerator=sum.reduce((s,row,i)=>s+(Math.abs(row[0])+Math.abs(row[1]))*table[i][1][0],0);
console.log({count,sum,numerator});
```
