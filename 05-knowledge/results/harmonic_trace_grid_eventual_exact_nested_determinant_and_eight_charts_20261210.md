# The eventual exact positive trace minimum is a finite nested recursion

December 10, 2026. The [all-size exponent theorem](harmonic_equispaced_trace_positive_determinant_sharp_exponent_all_sizes_20261210.md) extends to any finite fixed set of distinct integer chart positions scaled by s, because its divided-difference estimates depend only on that finite set. The equality cases of its recurrence go further: **for all sufficiently large s, every minimizing twist is one of an explicit finite family of nested signed-unit polynomials**. This gives an exact eventual algorithm, not only the exponent. At eight equally spaced charts the winner does *not* freeze a full parity first; it freezes one central unit, then four exact affine readings.

## The exact nested rule

Let S be any ordered list of n distinct integer positions, and require alternating signs on the grid sS, with the last sign positive. A global sign flip handles the opposite convention. For n=1 take g=1; otherwise form the following allowed first marked sets F:
1. the majority parity of the ordered list for odd n, or either parity for even n;
2. additionally, any singleton if n is a power of two.

Freeze the value at F to its signed unit c, and let Q_F(x)=prod_(a∈F)(x−sa). For each allowed nested twist H on the remaining ordered positions S minus F, form
    g(x)=c+Q_F(x) H(x).
These choices produce a finite family by recursion. At s≥2 every candidate has the required signs, since |Q_F|≥s at the residual points and the required sign of H is again alternating, with last sign positive. For all sufficiently large s the exact determinant minimum is the least of their value-products. Each such product is an integer polynomial in s after applying the fixed signs. Compare coefficient lists from highest degree downward to determine which candidate is eventually smallest.

In particular the leading constant K(S) can be computed with no polynomial comparisons:
    K({a})=1,
    K(S)= min_allowed F [
      prod_(a∈F,b∈S minus F)|b−a| · K(S minus F)].
This is an exact leading-constant rule, not a statement that all permitted nested polynomials have equal cost.

## Why this is exhaustive

In the exponent proof, let m be the size of the lowest comparable-magnitude group and k=n−m. Over the bad-sign regime k<floor(n/2) the integral lower exponent is strictly too high. In the other regime, equality is the odd-part interval equality with interval length m and start k+1. For m≥2, the same parity computation proving the interval bound shows equality only at start m or m+1: in each parity class the odd-term sum is strictly increasing with the starting point and the even-term bound is fixed. Thus m=ceil(n/2). For m=1 equality means oddpart(n)=1, so n is a power of two. The selected group must have zero sign changes, otherwise it pays another positive power of s. At size ceil(n/2) that means an entire parity class. This proves that any competitor with product O(s^E(n)) has the allowed first group, with constants uniform as s grows.

The remaining groups already pay their lower exponents in the size-group proof, whose sum in these equality cases is E(n). Hence the first group's product is bounded, so its entries are bounded. Since all are congruent mod s and have the same sign, for large s they are an identical signed integer. A minimizing twist can only be at an endpoint of the permitted constant-term edits, because the log-product is strictly concave on that interval. At that endpoint at least one value is signed 1. The other groups have magnitudes growing with s, so it is the first group which reads c=±1.

For recursion, after peeling off one group the objective on the residual twist is no longer literally the same unweighted product. It is a product of positive affine factors A_i(s)|H_i|+B_i(s), with A_i>0 and |B_i|/A_i=O(1/s). The entire argument persists for these perturbed objectives. They are uniformly within a factor 1+O(1/s) of the ordinary product after removing the fixed ∏A_i, so the exponent and group forcing are unchanged. They remain strictly log-concave under constant edits, so a signed unit is still forced. After another peel, at a remaining mark the new ratio of offset to main coefficient is
    (B_i/A_i + sign(g_i)c)/|Q_F(s a_i)| = O(1/s),
and signs of the residual again alternate. Inductively every minimizing twist is in the finite family. The same proof applies to any fixed integer grid shape because the comparison, divided-difference and monic remaindering estimates are uniform over its finitely many subsets.

## Eight equally spaced charts

For S=(0,1,…,7), there are 24 nested candidates, including both first-parity choices and the singleton possibilities. The two reflected winners use the freezing chains
    {3}, {0,2,5,7}, {1,6}, {4}
and its reversal. The exact eventual determinant is
    (3s−1)(48s⁵−2s+1)(s−1)
    · (144s⁷−24s⁵−s−1)(2s+1)(72s⁵−3s−1)(4s+1).
Its leading coefficient is 11943936 at degree 21. By contrast the best candidate freezing a parity first has leading coefficient 27216000. Thus the power-of-two exception in the group recurrence changes the optimal geometry, not only the proof. The recurrence also recovers the seven-chart formula and gives exact eventual determinant polynomials on demand for larger fixed boards.

Replay for any fixed grid; the arrays are polynomials in s in increasing degree order:

```js

const times=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const negp=(a,k)=>a.map(x=>x*k);
const sign=(n,i)=>((n-1-i)%2?-1n:1n);
function gen(A){
 let n=A.length;if(!n)return [{vals:[],det:[1n],tree:[]}];
 let F=[A.filter((_,i)=>i%2===0)];if(n%2===0)F.push(A.filter((_,i)=>i%2===1));
 if(n>=4&&(n&(n-1))===0)for(let x of A)F.push([x]);
 let all=[];
 for(let fr of F){
  const B=A.filter(x=>!fr.includes(x)),m=fr.length,c=sign(n,A.indexOf(fr[0]));
  for(const child of gen(B)){
   const vals=A.map(x=>{if(fr.includes(x))return [c];let f=fr.reduce((k,y)=>k*BigInt(x-y),1n);return [c,...Array(m-1).fill(0n),...negp(child.vals[B.indexOf(x)],f)];});
   const det=vals.reduce((p,a,i)=>times(p,negp(a,sign(n,i))),[1n]);
   all.push({vals,det,tree:[fr,...child.tree]});
  }
 }return all;
}
function cmp(a,b){if(a.length!==b.length)return a.length-b.length;
 for(let i=a.length-1;i>=0;i--)if(a[i]!==b[i])return a[i]<b[i]?-1:1;return 0;}

const candidates=gen([0,1,2,3,4,5,6,7]);
candidates.sort((a,b)=>cmp(a.det,b.det));
console.log(candidates[0]);

```

The result concerns rigid monogenic grids. It is a positive trace comparison on the original lattice, not on its saturation, and makes no global positivity claim.
