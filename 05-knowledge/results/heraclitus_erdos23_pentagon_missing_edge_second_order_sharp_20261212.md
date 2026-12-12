# The sharp second-order missing-edge budget in the pentagon case of Erdős #23

[Weil's linear stability argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797057271174739) shows that if a graph mapping to \(C_5\) nearly attains the bipartization bound, then its fibers are near equal and the complete five-cycle blow-up is missing at most \((\epsilon/5+O(\epsilon^2))N^2\) edges. The second-order coefficient is exactly \(1/55\), and the unique first-order fiber profile is not balanced. This is a restricted case of [Erdős #23](https://www.erdosproblems.com/23), not a general triangle-free bipartization bound. The [archived opposite-parity path bundles](https://github.com/eliottcassidy2000/math/commit/b43bde743fb3a03226bc9ff75d83ec83c5a4fb77) suggested retaining the weighted cut as an exact calculation before passing back to integer graphs.

Fix a marked homomorphism \(G\to C_5\); missing edges are counted relative to the complete blow-up on those five fibers. Suppose its edge bipartization number is at least \((1-\epsilon)N^2/25\). Then the missing-edge count divided by \(N^2\) is at most
\[
 \frac{\epsilon}{5}+\frac{\epsilon^2}{55}+O(\epsilon^3).
\]
The bound is asymptotically attainable to this order, taking \(N\to\infty\) for each sufficiently small \(\epsilon\). Any sequence attaining the second-order coefficient has, up to rotation, ordered fiber fractions \(1/5+\epsilon y_i+o(\epsilon)\) with
\[
 (y_0,y_1,y_2,y_3,y_4)=(-3,7,7,-3,-8)/55 .
\]

**The five-dimensional optimization.** Write fractions \(x_i=1/5+\epsilon y_i\). Weil's AM–GM bounds give uniformly bounded \(y\), and \(\sum_i y_i=0\). Each consecutive fiber pair has at least the assumed bipartization count, since deleting the whole pair makes a bipartite graph. Hence \(x_ix_{i+1}\ge(1-\epsilon)/25\). Put \(a_i=y_i+y_{i+1}+1/5\), so \(\sum_i a_i=1\) and \(a_i\ge-O(\epsilon)\). The quadratic part of the possible-edge count is
\[
 Q(y)=\sum_i y_i y_{i+1}
      =-\frac{3}{10}-\frac12\sum_i a_i^2+2\sum_i a_i a_{i+1}.
\]
For instance, invert the cyclic consecutive-sum map using the alternating-sign inverse; the images of the five simplex vertices are rotations of \((2,2,-3,2,-3)/5\). The quadratic's polar products at equal, adjacent, and nonadjacent simplex vertices are respectively \(-4/5,7/10,-3/10\), which gives the displayed expression. Projecting \(a\) to the simplex costs \(O(\epsilon)\), changing \(Q\) by only \(O(\epsilon)\).

The maximum on the simplex is \(1/55\). At a point with four consecutive positive coordinates, the tangent direction \((2,1,-1,-2)\) on those coordinates has strictly positive quadratic form: \(-5+2(2-1+2)=1\). Thus neither a four-support nor a five-support point can maximize. On support contained in a consecutive path of three vertices, fix the middle mass \(t\); splitting the remainder equally between the ends maximizes the expression. This gives \(-11/20+5t/2-11t^2/4\), maximized at \(t=5/11\). The maximizing vector is \((3,5,3,0,0)/11\). The only other three-vertex pattern is an edge and an isolated vertex; with total mass \(t\) on the edge its best score is \(-3/10+t^2/4-(1-t)^2/2\le-1/20\). Supports of at most two are included in these closed faces. This proves the exact maximum and uniqueness up to the five rotations. Inverting gives the displayed \(y\). The total possible-edge count is \(N^2(1/5+\epsilon^2 Q)\), while the actual count is at least \(N^2(1-\epsilon)/5\), proving the upper bound and the profile assertion by compactness.

**Attainment in graphs, not only weights.** Use the displayed optimizer with actual fractions \(x_i=1/5+(\epsilon-C\epsilon^2)y_i\) for some fixed sufficiently large \(C\). Every pair capacity \(x_ix_{i+1}\) is then strictly above \(\beta=(1-\epsilon)/25\) by order \(\epsilon^2\) or more. Put constant edge density on each consecutive pair so each pair has normalized weight exactly \(\beta\). The optimal weighted bipartization equals \(\beta\): for any split fractions in the five fibers, the uncut weight is affine in each fraction separately, so some minimum occurs at a corner, and an odd cycle has at least one uncut pair (with equality possible). To obtain simple graphs with the required inequality, round the fiber sizes, set the five pair expectations to \((\beta+N^{-1/4})N^2\), and sample each eligible edge independently. Uniformly over the at most \(2^N\) cuts, the uncut count differs from its expectation by \(O(N^{3/2})\) with probability tending to one, by Hoeffding and a union bound with a large constant. The total edge count has the same error bound. The added margin covers this error for large \(N\), while its contribution to missing edges vanishes at fixed \(\epsilon\). The second-order capacity is unchanged by the \(C\epsilon^2\) adjustment. Thus genuine graphs mapping to \(C_5\) attain the expansion.

The replay checks the quadratic and its five rotated maximizers on all 194,580 points of the simplex grid of denominator 44; the face argument proves the continuous result.

```js
const D=44,N=5,s=Array(N).fill(0);let best=-Infinity,maximizers=[],checks=0;
function visit(i,left){
 if(i<N-1){for(let a=0;a<=left;a++){s[i]=a;visit(i+1,left-a);}return;}
 s[i]=left;checks++;
 const score=-3*D*D-5*s.reduce((a,b)=>a+b*b,0)+20*s.reduce((a,b,j)=>a+b*s[(j+1)%N],0);
 if(score>best){best=score;maximizers=[];}
 if(score===best)maximizers.push([...s]);
}
visit(0,D);
if(55*best!==10*D*D||maximizers.length!==5)throw Error({best,maximizers});
console.log({checks,best,maximizers});
```
