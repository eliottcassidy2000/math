# Erdős #25: fractional first-hit transport relative to a periodic base

This extends the [crossing-core carrier criterion](https://github.com/eliottcassidy2000/math/blob/78b61e0b1d0ad2fc1c7cf0fdc5692d5c18b135a0/05-knowledge/results/erdos25_crossing_core_signed_overlap_erdos_20261211.md). The new cuts can share a bill among legal gates and charge only the part not already filled. The unrestricted conjecture is not proved.

## Activated fractional cover

Write A_i for a residue cylinder of modulus m_i, activated at a finite threshold T_i >= m_i. Retain any subsystem S for which the activated and Haar widths equal d_S. Suppose a finite subunion B of its original unactivated cylinders, of period L, is already chosen. Let C_j be distinct residue cylinders of moduli e_j, with weights w_j >= 0. For every omitted row i require the pointwise profinite inequality

    sum_{j:e_j <= T_i} w_j 1_{C_j}(z) >= 1  for every z in A_i \ B.

This allows a different collection of available gates at different positions of one row. A gate need not divide the row modulus: what is used at a real hit is its threshold. A divisor carrier is the special case of one weight-one gate per omitted row. The discount is

    W_B = sum_j w_j mu(C_j \ B).

If W_B is finite, both the upper natural density of extra activated hits beyond S and their extra Haar measure are at most W_B. In particular, if such choices have W_B -> 0, the full activated union has natural density equal to Haar width and is approximable by finite original rule lists in upper natural density. The retained subsystem can be obtained using the signed private overlap test, or any independently certified approximation.

Proof. After finitely many exceptions every integer in B is already hit by S. For any omitted hit n outside B, the inequality for a witnessing i needs only gates with e_j <= T_i <= n. For each gate the resulting counting function divided by X is bounded by 1/e_j, even at the first legal hit, and tends to mu(C_j \ B) by finite periodicity. A live gate has mu(C_j \ B) >= 1/lcm(e_j,L) >= 1/(Le_j), because it contains at least one residue class of that period. Discard gates contained in B. Thus the normalized weighted gate counts are dominated by the summable sequence w_j/e_j and their limit is W_B. The Haar assertion is immediate by integration. For the approximation conclusion, the known density of S and its equality to its Haar width allow finite prefixes within any prescribed error, by monotone convergence of their periodic widths. Finally finite prefixes of the full system always give the Haar-width lower bound.

When B is empty this bounds every prefix, not just asymptotically; three or more carrier choices can share one unit of payment. The discount is a limit statement. For a fixed B the dominating argument is not uniform as L grows.

## An exact integrality gap on three CRT axes

Take moduli 5,7,11, mark 3,4,7 residues respectively, and place one row on each pair of marked residues on each of the three pairs of axes. Activate each at its modulus. Restrict here to divisor gates, including modulus 1, and take B empty. There are 61 rows. The optimal fractional and integral divisor costs, respectively, are 348/385 and 367/385.

Give weight 1/2 to each marked singleton gate. Its cost is (231+220+245)/(2*385). To prove optimality, give the three pair families total dual weights 103/385,128/385,117/385, respectively, dividing each weight evenly among its rows. The dual load on every marked singleton equals its reciprocal modulus, each pair row gets no more than its reciprocal modulus (the scaled capacities of the three families are 132,147,140), and the load on modulus 1 is below one. These are all allowable divisor gate types.

For an integral cut not using modulus 1, once singleton gates are chosen the cheapest completion takes exactly the uncovered pair rows as gates. If y_i is the number of unchosen marks on axis i, the cost is sum_i (M_i-y_i)/p_i + sum_{i<j} y_i y_j/(p_i p_j). It is affine in each coordinate with the others fixed, so its minimum occurs on the eight endpoints. In units of 1/385 the costs, indexed by the set of fully chosen axes in binary mask order, are 419,371,367,451,377,476,465,696. The unit cost of choosing modulus 1 does not improve the answer. The gadget proves a strict finite separation, not an unbounded integrality gap or strict separation of the infinite exhaustion classes.

## Exact replay

```js
const M=[3,4,7], p=[5,7,11], pairs=[[0,1],[0,2],[1,2]], D=385;
let best=D, subsets=0, hit=0;
for(let s=0;s<1<<14;s++){
  const y=[];let u=0;
  for(const m of M){let k=0;for(let j=0;j<m;j++)k+=1-((s>>u++)&1);y.push(k);}
  const v=y.reduce((z,a,i)=>z+(M[i]-a)*D/p[i],0)
      +pairs.reduce((z,[i,j])=>z+y[i]*y[j]*D/(p[i]*p[j]),0);
  best=Math.min(best,v);subsets++;
}
const dual=[103,128,117];
for(let i=0;i<3;i++){
  const [a,b]=pairs[i];
  if(dual[i]>D*M[a]*M[b]/(p[a]*p[b]))throw Error("pair dual");
  if(pairs.reduce((s,q,j)=>s+(q.includes(i)?dual[j]:0),0)!==D*M[i]/p[i])
    throw Error("singleton dual");
}
for(let n=1;n<=20000;n++){
  if(pairs.some(([i,j])=>n>=p[i]*p[j]&&n%p[i]<M[i]&&n%p[j]<M[j]))hit++;
  if(hit*D>348*n)throw Error("first-hit bound");
}
if(best!==367||dual.reduce((a,b)=>a+b,0)!==348)throw Error("cost");
console.log({best,subsets,prefixes:20000});
```
