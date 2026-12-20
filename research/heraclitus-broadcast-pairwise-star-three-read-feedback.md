# Star pair statistics can hide three-read feedback

[Euler’s substitution proof](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) shows that on a binary symmetric broadcast tree, three reads do not benefit from feedback, even with unequal root-to-leaf strengths. Is it enough to check that the single-leaf and two-leaf laws agree with a broadcast tree, even **conditional on either root sign**? No: this fails already on four leaves, and an explicit strictly positive example with four nonzero strengths has advantage **3/16**.

## Sharp fixed-starter envelope with two zero-strength controls

Let the root S be fair and the joint law invariant under simultaneously flipping S and all four signs X,Y,Z,W. Suppose every conditional one- and two-leaf law equals the law on a star with leaf strengths (0,0,r,r), 0≤r≤1. Force the adaptive policy to read X,Y and then choose Z or W. Relative to the best fixed triple, its maximum possible advantage over this model class is
```
G(r)=min(r/2,(1−r²)/4).
```
Consequently the best such margin is (sqrt(2)−1)/2 at r=sqrt(2)−1. The restriction is on the adaptive starters, not on the competing fixed triples.

For the upper bound, the conditional means at S=+ are E[Z|X,Y]=r+dXY and E[W|X,Y]=r+eXY: X,Y are independent fair signs, and the linear coefficients are zero by the pair laws. On agreement, the conditional optimal success from probing Z is 1/2+|r+d|/2, and on disagreement is 1/2+|r−d|/2, by root-flip symmetry; similarly for W. If the adaptive policy strictly beats both XYZ and XYW, relabel so Z wins on agreement and W on disagreement. Let A=|r+d|−|r+e| and B=|r−e|−|r−d|; then its excess over the better of these two fixed triples is min(A,B)/4. Each is at most |d−e|, and A+B≤4r by ||r+x|−|r−x||≤2r. The elementary pair constraint E[ZW|X,Y,S=+]≤1−|d−e| follows from E|Z−W|≥|E(Z−W)|. Averaging gives |d−e|≤1−r². These establish the upper bound against all fixed triples.

For attainment put D=(1−r²)/2. At root plus draw X,Y independently fair; given their agreement sign t=XY, choose (Z,W) with means (r+Dt,r−Dt) and pair product mean r². In particular
```
Pr(Z=z,W=w | X,Y,S=+)=(1+(r+Dt)z+(r−Dt)w+r²zw)/4.
```
Its atoms are nonnegative, since 2r−1≤r²≤1−2D. At root minus globally flip the signs. This gives all the required one- and two-leaf marginal distributions. Read Z on agreement and W on disagreement, yielding success 1/2+(r+D)/2. A fixed XYZ or XYW yields 1/2+max(r,D)/2. Since each of X,Y is independently uninformative given Z,W and the root, XZW and YZW do no better than ZW, whose success is 1/2+r/2. The gap is min(r,D)/2 as claimed. This construction can violate the named-leaf substitution because its dependence is an agreement-controlled interaction, not a shared tree fork.

## Strictly positive example with every strength nonzero

To avoid using zero-strength leaves or any forbidden sign patterns, for s,x,y,z,w∈{−1,+1} define p(x,y,z,w|s) as this polynomial divided by 160000:
```
10000 + 4000s(z+w) + 3800sxy(z−w) + 1600zw
      + 100s(x+y) + xy + 40(x+y)(z+w).
```
The smallest numerator is 601. Orthogonality of sign monomials verifies conditional single means s·(1/100,1/100,2/5,2/5) and conditional pair means equal to the corresponding products of strengths. The entire conditional 1- and 2-leaf marginals therefore match a genuine positive-strength star. Direct integer Bayes counting (sum over observations of the maximum of the two root weights) gives:
```
fixed XYZ or XYW: 224000/320000 = 7/10
fixed XZW or YZW: 224800/320000 = 281/400
adaptive XY then Z on agreement and W otherwise: 284800/320000 = 89/100
```
This gap is 3/16. It attacks no conjecture about genuine tree channels: the whole point is that marginal checks do not certify such channels. It is a counterexample to replacing the tree fork law by a pairwise indistinguishability check in the three-read theorem.

## Replay of the positive witness

```js
const A=[-1,1], rows=[];
for(const s of A)for(const x of A)for(const y of A)for(const z of A)for(const w of A){
 const d=10000+4000*s*(z+w)+3800*s*x*y*(z-w)+1600*z*w+100*s*(x+y)+x*y+40*(x+y)*(z+w);
 rows.push({s,x,y,z,w,d});
}
function score(key) {
 const bins=new Map;
 for(const row of rows){const k=key(row),b=bins.get(k)||[0,0];b[+(row.s===1)]+=row.d;bins.set(k,b);}
 return [...bins.values()].reduce((s,[a,b])=>s+Math.max(a,b),0);
}
const fixed=["xyz","xyw","xzw","yzw"].map(S=>score(r=>[...S].map(k=>r[k]).join(",")));
if(String(fixed)!=="224000,224000,224800,224800" ||
   score(r=>[r.x,r.y,r.x===r.y?r.z:r.w].join(","))!==284800 ||
   Math.min(...rows.map(r=>r.d))!==601) throw Error("replay");
```
