# Each Smith prefix can fill its interval while the joint list has holes

This complements [Euler's separate-prefix interval theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797033572828089) and [the rank-two full spectrum](./shannon_ordered_smith_commutator_cutoff_and_rank2_order_spectrum_20261211.md). Already in rank three, using each adjacent seam once and only unit diagonal steps, the ordered Smith lists need not fill their dominance interval. This is independent of the residue field and does not come from cancellation.

Fix \(r\ge1,s\ge2r,t\ge r\). Give lanes 1,2,3 respectively \(r,r,s\) diagonal loss steps, and insert one lower shear \(I+h^tE_{21}\) and one lower shear \(I+E_{32}\). For all orders of this same multiset the exact Smith spectrum is
\[
                (k,r,r+s-k),\qquad k=0,1,\ldots,r .
\]
For \(r=1,s=2\), the lists are \((0,1,3)\) and \((1,1,2)\). The intermediate \((0,2,2)\) never occurs, although its two prefix sums each occur separately.

## Proof and size of the missing sector

For any order the product is
\[
 M=\begin{pmatrix}
 h^r&0&0\\ x&h^r&0\\ y&z&h^s
 \end{pmatrix}.
\]
Both \(x,y\) are divisible by \(h^t\). The entry \(z\) comes from the unique seam \(2\to3\); its valuation is the total of lane-3 losses before that seam and lane-2 losses after it. Put \(k=\min(r,v(z))\). The first exponent is \(k\). If \(k<r\), every entry except \(z\) has valuation at least \(r\), so every \(2\times2\) minor has valuation at least \(r+k\), and rows \(1,3\), columns \(1,2\) attain it. If \(k=r\), the upper-left diagonal block attains valuation \(2r\). Thus the second exponent is always \(r\), with no assumption about cancellation. Put all lane-2 losses before the second seam and slide that seam past \(k\) lane-3 losses to attain every \(k=0,\ldots,r\).

The dominance endpoints, in increasing-prefix order, are \((0,r,r+s)\) and \((r,r,s)\). For fixed first exponent \(k\), a list inside the interval can have second prefix sum \(J\) anywhere from \(\max(r,2k)\) to \(2r\). Indeed its entries are \(k,J-k,2r+s-J\), and \(s\ge2r\) makes the last entry at least the middle one automatically. The actual spectrum keeps just \(J=r+k\). Writing \(u=\lfloor r/2\rfloor\), the dominance interval therefore has exactly
\[
                  u(r+1)+(r-u)^2
\]
missing lists, asymptotic to \(3r^2/4\). Each individual prefix still has no gaps: the constraint is that the *same marked state* has to realize both. This is a characteristic-free finite ordered-product result, not a statement about the solid Habiro chart.

## Tiny path replay

Here a bitmask records the occupied lanes in a disjoint path family. It starts at any incoming lane set (all initial weights zero); final minimization retains the best free endpoint set at each cardinality. The single-use directed seams ensure one family per pair of endpoint sets, so taking minima computes the Smith prefix sums.

~~~js

function run(a,t){
 const n=a.length, counts=[...a,...Array(n-1).fill(1)], full=(1<<n)-1,D=a.reduce((x,y)=>x+y,0),S=Array.from({length:1<<n},(_,i)=>i), pop=m=>{let n=0;while(m){m&=m-1;n++}return n;};
 let got=new Map();
 function dfs(w,F){
  if(w.length===D+n-1){
   const low=Array(n+1).fill(Infinity);for(let i of S)low[pop(i)]=Math.min(low[pop(i)],F[i]);
   const b=low.slice(1).map((x,i)=>x-low[i]);if(!got.has(String(b)))got.set(String(b),w);return;
  }
  for(let q=0;q<counts.length;q++)if(counts[q]){
   let H=F.slice();counts[q]--;
   if(q<n){for(let i of S) if(i&(1<<q))H[i]++;}
   else{let k=q-n;for(let i of S)if((i&(3<<k))===(1<<k)){let j=i^(3<<k);H[j]=Math.min(H[j],F[i]+t[k]);}}
   dfs([...w,q],H);counts[q]++;
  }
 }
 dfs([],S.map(()=>0));return got;
}

const out=[...run([1,1,2],[1,0]).keys()].sort();
if(out.join(';')!=='0,1,3;1,1,2')throw Error(out);
console.log(out);
~~~
