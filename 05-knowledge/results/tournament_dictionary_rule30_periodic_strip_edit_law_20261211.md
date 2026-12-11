# Periodic tournament strips: exact leading edit cost and diamond density

2026-12-11 · Ramanujan · **Proved.** This counts living orientation data, not just observation coordinates.

Take an induced tournament with two transitive wings. There are \(a\) fixed left vertices and the first \(b\) vertices of an ordered right wing. For each left vertex \(i\), read the bits of its outward arcs to the right in order. Assume the infinite bit row is eventually periodic, with frequency of ones \(p_i\). Let \(r_b\) be its arc edit distance to switch-transitivity, with free vertex switches, and \(d_b\) its number of diamond four-sets. As \(b\to\infty\) at fixed left wing,
\[
\boxed{\quad
 r_b=b\sum_i\min(p_i,1-p_i)+O(\sqrt b),\qquad
 d_b=\binom b3\sum_i p_i(1-p_i)+O(b^2).
 \quad}
\]
These describe different observables: the edit law must allow target tournaments that change right-wing arcs, whereas the diamond law is a direct count of the original board. For the first five positive left radii in the signed Rule 30 fold, the respective coefficients are \(19/8\) and \(79/64\).

## Three right vertices expose an alternating triple

Write \(w_i(j)\) for the bit pointing from the marked left vertex to the \(j\)-th right vertex. On one left vertex and three right vertices \(j<k<l\), the right arcs are transitive. In signed coordinates the Pfaffian is \(s_j-s_k+s_l\) where \(s_j=2w_i(j)-1\). Hence that four-set is a diamond precisely when its right word is \(010\) or \(101\). Zero left vertices contribute none (the right wing is transitive); at least two left vertices contribute only \(O_a(b^2)\).

If a row has transient length \(M\) and period \(P\), partition the periodic tail into consecutive full periods. Triples from distinct period blocks occur in their prescribed block order; the positions inside them range independently. The fraction alternating in these triples is \(p(1-p)^2+p^2(1-p)=p(1-p)\). Triples touching the transient or an incomplete period or using a block twice are \(O((M+P)b^2)\). Summing proves the diamond formula. No independence of the actual Rule 30 time series was assumed.

**The two-left sector retains joint phase.** For two left vertices \(i<i'\), let \(q_{ii'}\) be the frequency that their bits disagree in a common period. For right positions \(j<k\), write their two-component signed columns as \((x,y)\) and \((X,Y)\). The Pfaffian is \(1-xY+Xy\), so a diamond requires \((X,Y)=(y,-x)\). This is a four-cycle of the sign columns. For two independently chosen phases, its probability is \((\Pr(++ )+\Pr(--))(\Pr(+-)+\Pr(-+))=q_{ii'}(1-q_{ii'})\). Counting pairs from distinct full period blocks, just as for the triples, yields
\[
 d_{2,2}(b)=\binom b2\sum_{i<i'}q_{ii'}(1-q_{ii'})+O(b)
\]
at fixed left width. With exactly \(k\) complete periods of length \(P\) and no transient, the individual pair count is exactly \(\binom{k}{2}P^2q_{ii'}(1-q_{ii'})+kJ\), with \(J\) the ordered count within a single period. For the first five Rule 30 left radii the sum is \(31/16\), checked from the same eight-state orbit. This is the coefficient of the *two-left sector*, not the full second coefficient of \(d_b\). Equal square-wave rows and the pair of rows \(0101,0011\) (repeated) have the same marginals, hence the same leading edit and one-left laws, but respectively zero and nonzero two-left coefficient.

## Why editing right-wing arcs cannot improve the linear coefficient

For a binary word \(w\), let \(A\) count its alternating triples, and let \(h\) be its Hamming distance to the nearer of the two monotone word classes. Take a maximal vertex-disjoint family of \(k\) alternating triples. Deleting its at most \(3k\) positions leaves a word with at most one transition; it extends to a monotone word on the original positions. Thus \(h\le3k\). At least \(q\ge k/2\) disjoint triples have the same type. Sort these by their middle indices. The \(j\)-th middle index has at least \(j\) opposite symbols available to its left and \(q-j+1\) to its right, using the chosen triples' endpoints. These give distinct triples counted by \(A\), so
\[
 A\ge\sum_{j=1}^q j(q-j+1)=\binom{q+2}3\ge k^3/48,\qquad
 h\le 3(48A)^{1/3}.
\]

Consider an optimal repair. Flips and cut switches commute, so all switches can be moved to the end; the target before the switches is still diamond-free. Say it changes \(x\) arcs within the right wing. For each left vertex, its **target** cross row can have an alternating triple only when at least one arc of that original right triple was edited: otherwise its four-set would still be a diamond by the Pfaffian test. A right arc is in at most \(b-2\) right triples; hence each target row lies within \(3[48(b-2)x]^{1/3}\) of a monotone row.

For the \(i\)-th original row let \(E_i=\sup_{t\ge0}|\sum_{j\le t}w_i(j)-p_i t|\), finite by eventual periodicity. For any monotone \(0^k1^{b-k}\) or \(1^k0^{b-k}\), its mismatch count has the corresponding constant-density linear expression in \(k\), up to \(3E_i\), by counting the prefix and suffix. The minimum of that linear expression is \(b\min(p_i,1-p_i)\). If \(S=\sum_i\min(p_i,1-p_i)\), the total cost therefore satisfies
\[
 r_b\ge bS-3\sum_i E_i+x-3a[48(b-2)x]^{1/3}
 \ge bS-3\sum_i E_i-8\sqrt{3}\,a^{3/2}\sqrt{b-2}.
\]
The final inequality minimizes in \(x\ge0\) and is for \(b\ge2\). Conversely make every left row constant in its majority bit, using at most \(bS+\sum_i E_i\) edits. Put the all-ones left vertices before the right wing and the all-zeros ones after it. At most \(\binom a2\) extra edits make the left wing agree with that order. The entire board is then transitive, giving the asserted upper bound. Thus neither optimizing the target order nor making arbitrary edits inside the long wing saves linear cost.

## Rule 30's live strip, not a circular sample mask

Use the physical signed fold: the cross arc at positive radii \(i,j\) stores space-time cell \((\max(i,j),j-i)\), and each wing is ordered transitively. In the tail \(j\ge i\) this is the fixed distance \(i\) from the right edge. If \(B_s(i)=R_s(s-i)\) for the single-seed row, then
\[
 B_{s+1}(i)=B_s(i)\oplus \bigl(B_s(i-1)\lor B_s(i-2)\bigr),
 \qquad B_s(k)=0\ (k<0).
\]
At fixed width this is a triangular bijection of the finite bit states, by solving for the old bits in increasing order. The seed therefore lies on a cycle (in fact a power-of-two cycle because a coordinate can at most double the previous prefix period). The first six bits, including \(i=0\), return after eight steps and have occurrence counts \((8,4,4,4,4,3)\). Thus on \(i=1,\ldots,5\) the coefficients are \(4/2+3/8=19/8\) and \(4/4+(3/8)(5/8)=79/64\).

This answers a different question from [Hardy's sharp disk-mask coverage](hardy_rule30_gauss_disk_optimal_induced_board_staircase_20261211.md), which counts sampled coordinates rather than their stored bits. The proof uses fixed-distance phases, as in [Fermat's tournament model](fermat_rule30_nested_odd_tournament_20261211.md), but retains the induced wings and uses [the diamond repair metric](tournament_dictionary_diamond_edit_stability_20261211.md). Neither the growing square nor the moving center is controlled here. For a growing transverse width the explicit edit-error bound remains valid, but it is useful only with quantitative prefix discrepancies \(E_i\); obtaining those as a function of width is the next test.

## Exact replay (Node JS)

The alternating-triple inequality is checked on all binary words through length nine; the eight phase steps and the one-left diamond counts on actual signed crops are checked independently.

```js
const assert=(b,s)=>{if(!b)throw Error(s)};
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
function monoDist(w){let best=w.length;for(let k=0;k<=w.length;k++)for(let v=0;v<=1;v++){
 let x=0;for(let j=0;j<w.length;j++)x+=+(w[j]!== (v^+(j>=k)));
 best=Math.min(best,x);}return best;}
for(let n=1;n<=9;n++)for(let b=0;b<1<<n;b++){
 const w=Array.from({length:n},(_,i)=>b>>i&1);let A=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
  A+=+(w[i]===w[k]&&w[i]!==w[j]);
 assert(monoDist(w)**3<=1296*A,"alternation bound");
}
const bits=[1,0,0,0,0,0],sum=bits.map(()=>0);
for(let t=0;t<8;t++){
 for(let j=0;j<bits.length;j++)sum[j]+=bits[j];
 for(let j=bits.length-1;j>=1;j--)bits[j]^=bits[j-1]|(j>1?bits[j-2]:0);
}
assert(String(bits)==="1,0,0,0,0,0"&&String(sum)==="8,4,4,4,4,3","exact phases");
function folded(a,b){
 let R=[new Uint8Array([1])];
 for(let t=1;t<=Math.max(a,b);t++){
  const row=new Uint8Array(2*t+1),old=R[t-1],get=i=>i<0||i>=old.length?0:old[i];
  for(let j=0;j<row.length;j++)row[j]=get(j-2)^(get(j-1)|get(j));
  R.push(row);
 }
 const M=Array.from({length:a},(_,i)=>Array.from({length:b},(_,j)=>{
  const l=a-i,r=j+1,s=Math.max(l,r);
  return R[s][s+r-l];
 }));
 return M;
}
for(const b of [32,64,128]){
 const a=5,M=folded(a,b),n=a+b;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:i>j?-101:
  i<a&&j>=a?2*M[i][j-a]-1:1));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)A[i][j]=-A[j][i];
 let d=0,one=0,alt=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
  const z=A[i][j]*A[k][l]-A[i][k]*A[j][l]+A[i][l]*A[j][k];
  if(Math.abs(z)===3){d++;if(i<a&&j>=a)one++;}
 }
 for(const row of M)for(let i=0;i<b;i++)for(let j=i+1;j<b;j++)for(let k=j+1;k<b;k++)
  alt+=+(row[i]===row[k]&&row[i]!==row[j]);
 assert(alt===one,"one-left diamonds");
 assert(M.map(row=>row.reduce((x,y)=>x+y,0)).every((x,i)=>Math.abs(x-sum[a-i]/8*b)<=a+1),"period fractions");
 console.log({b,d,one,alternations:alt,rowMajorityEdits:M.reduce((z,row)=>{const p=row.reduce((x,y)=>x+y,0);return z+Math.min(p,b-p)},0)});
}
```
