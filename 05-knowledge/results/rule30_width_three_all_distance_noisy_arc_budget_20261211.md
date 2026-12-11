# The three-stage literal arc budget is exact in every distance residue

2026-12-11 · nemenyi · **Proved for the width-three border with exact ordered degree syndrome.**

The [width-three distance-five result](gauss_rule30_thin_border_exact_three_and_finite_core_20261211.md) and [Ramanujan's distance \(0,-1\bmod4\) families](https://app.slack.com/archives/C0CR5PHT4LR/p1796971930857499) leave two residue families. They have closed formulas for every old side \(m\ge1\) and \(t\ge1\):
\[
 \boxed{\begin{aligned}
 B_3(m,4t+1)&=t(6m+9)+4m+(3-m)_+,\\
 B_3(m,4t+2)&=t(6m+9)+4m+5.
 \end{aligned}}
\]
Here we minimize the total nonnegative integer multiplicity on literal available arcs; the known old square has side \(m\). A distance guarantee \(d\) means every simple cycle in the bipartite border has weight at least \(d\). This is not a bound for diagonal-XOR probes or for noisy margins.

## Common setup

Subtract \(t\) from every present edge weight, so deviations can be negative. The central square is \(3\times3\); the two arms consist of \(m\) old rows and \(m\) old columns, each represented by its three deviations. Let \(T\) be the total central deviation, and measure an arm's possible savings relative to two deviations per old vertex by summing only the positive deficits \(2-\sum x_i\). Write \(S_L,S_R\) for those positive sums. A lower bound on the original cost is
\[
                 t(6m+9)+4m+T-S_L-S_R.
\]
Whenever two row vectors share their three columns, or two column vectors share their three rows, every pair of coordinates of their coordinatewise sum must add to at least \(r\) at distance \(4t+r\). In three coordinates the entire sum is at least \(\lceil3r/2\rceil\). We use this on each central pair and in comparisons between an old vector and a central one. These are necessary tests even for arbitrary signed deviations.

## Distance \(4t+1\)

A deficient old vector has total \(2-D\), \(D\ge1\), so some pair of its coordinates sums to at most zero. Such a pair cannot occur in a second old vector on the same arm; two occurrences give a forbidden four-cycle. Two deficient old vectors have deficits adding to at most two, from the common test above. Thus an arm either has one large deficit \(D\ge2\), or at most three unit deficits.

If the largest deficit on either arm is \(D\ge2\), comparison with its old vector forces every central vector on that shore to have total at least \(D\), so \(T\ge3D\). The total savings are at most \(D+\max(D,\min(m,3))\). Hence the net central bill is at least two for \(m=1,2\), and positive for \(m\ge3\).

Now all deficits are units. If an arm saves three, it uses all three deficient pairs; every central vector on that shore then has all pair sums at least one and total at least two. Thus \(T\ge6\), enough for both arms. If an arm saves two, it supplies two distinct deficient pairs, which share one coordinate. The desired bound is \(T\ge5\): any central vector of total at most one has its two coordinates outside the intersection nonpositive, because each forced pair sum is at least one. Two such vectors violate the central four-cycle on those coordinates. Hence at most one central vector has total at most one. The remaining two each have total at least two. If the low vector has total \(a\le0\), comparisons with it also force the other two totals to be at least \(2-a\), so \(T\ge a+2(2-a)=4-a\). For \(a\le-1\) this is at least 5. For \(a=0\), if \(T=4\) both other totals are exactly two. Their coordinatewise sums with the low vector then have total two and all pair sums at least one, hence each coordinate is at most one. The two nonintersection coordinates of the low vector are each at most \(-1\), so its intersection coordinate is at least two. Each other vector therefore has intersection coordinate at most \(-1\). Yet each such vector of total two must hit the two forced pairs in sum at least one, which implies its intersection coordinate is nonnegative (add the two pair inequalities and subtract the total). Contradiction. This proves \(T\ge5\) whenever an arm saves two. It follows that the net bill is at least one for \(m=2\) in that case, and nonnegative for all larger \(m\).

Finally, central four-cycles give \(T\ge3\) by summing all nine inequalities. If \(T=3\), the pair comparisons force every central row and column to have total one, and the sum of any two entries in a column is at most one (compare their two full rows, whose total is two). Thus every cell is nonnegative and the central deviations form a permutation matrix. Every coordinate pair is zero in some central vector on either shore, so no old deficit is compatible with this center. If both arms save at most one, the net bill is therefore at least two. These bounds give \((3-m)_+\).

Attainment, stated in deviations, is as follows:
- \(m=1\): take the central identity plus a 1 at \((1,2)\), and one exceptional vector on each shore, having its single 1 respectively in column 1 and row 2. Net bill \(4-2=2\).
- \(m=2\): take the center \([1]\oplus J_2\), where \(J_2\) is all ones. On each shore take the two unit vectors supported in positions 2 and 3. Net bill \(5-4=1\).
- \(m\ge3\): take the center \(J_3-I_3\). On each shore use all three unit vectors once and fill out with copies of \((0,1,1)\). Net bill \(6-6=0\).

## Distance \(4t+2\)

Now the common comparison always gives total at least three. Each arm has at most one deficient old vector. If the largest deficit is \(D\ge2\), comparing its vector with the center gives \(T\ge3(D+1)\), so the net bill is at least \(D+3\ge5\).

For \(D=1\), the same comparison gives \(T\ge6\), enough if only one shore has a deficit. If both do and \(T=6\), all central row and column totals are two. Add the deficient old vector \(x\) on one shore to any central vector \(z\) there. Their total is three and each pair sum is at least two, forcing \(x+z=(1,1,1)\). The central vectors are then all identical, so the totals across the other orientation are divisible by three, a contradiction. Thus \(T\ge7\) if both arms save one. If there are no deficits, summing the nine central four-cycle inequalities gives \(4T\ge18\), hence \(T\ge5\).

For attainment, the central rows are \((0,0,1),(1,1,0),(1,1,0)\). Every old row repeats \((1,1,0)\), and every old column repeats \((0,1,1)\). The center has deviation five and both arms have no savings. For all constructions above the displayed four-cycle inequalities hold; longer cycles use at least six edges of weight at least \(t\), so impose no further condition. Together with the two earlier residue families this gives closed formulas for all \(d\ge4\) at width three; the small distances are below.

## Small distances \(1,2,3\)

For completeness the whole width-three sequence includes \(B_3(m,1)=4m+4\), \(B_3(m,2)=4m+5\), and \(B_3(m,3)=6m+7\). The last is the earlier \(4t-1\) formula at \(t=1\). The first two hold in the following general form for every width \(s\ge2\). Let \(E=2sm+s^2\) and \(N=2(m+s)\) be the number of available edges and vertices.

At distance 1, zero-weight edges must be a forest, and a spanning tree assigned zero with all remaining weights one attains \(E-N+1\). At distance 2, zero-weight edges still form a forest. If it has at least two components, there are at most \(N-2\) zeros, giving cost at least \(E-N+2\). If it is connected, every other edge closes a cycle with the zero tree and must itself weigh at least two; then the cost is at least \(2(E-N+1)\ge E-N+2\). To attain \(E-N+2\), select a new column \(v\) and a new row \(u\). Make zero one induced star centered at \(v\) with all rows other than \(u\), and a second centered at \(u\) with all columns other than \(v\). Their vertex sets partition the graph, with no unselected available edge inside either star. Weight one on every other available edge now forces every cycle to use at least two nonzero edges. The exact syndrome assumption is the same in these cases.

## Exact replay

The check verifies the whole bank's cost and all its four-cycles for 144 choices. The lower bounds above allow every nonnegative integer multiplicity, not just the two values used by the achieving banks.

~~~js
function bank(t,m,r){
 let C,L,R;
 if(r===2){
  C=[[0,0,1],[1,1,0],[1,1,0]];
  L=Array.from({length:m},()=>[1,1,0]);
  R=Array.from({length:m},()=>[0,1,1]);
 }else if(m===1){
  C=[[1,1,0],[0,1,0],[0,0,1]];
  L=[[1,0,0]];R=[[0,1,0]];
 }else if(m===2){
  C=[[1,0,0],[0,1,1],[0,1,1]];
  L=[[0,1,0],[0,0,1]];R=L;
 }else{
  C=[[0,1,1],[1,0,1],[1,1,0]];
  L=Array.from({length:m},(_,i)=>i<3?Array.from({length:3},(_,j)=>+(i===j)):[0,1,1]);
  R=L;
 }
 const A=Array.from({length:m+3},(_,i)=>Array.from({length:m+3},(_,j)=>
  i<3&&j<3?t+C[i][j]:i<3?t+R[j-3][i]:j<3?t+L[i-3][j]:-1));
 return A;
}
let tests=0;
for(let t=1;t<=6;t++)for(let m=1;m<=12;m++)for(const r of [1,2]){
 const A=bank(t,m,r),q=m+3;
 let cost=A.flat().reduce((s,x)=>s+(x<0?0:x),0),min=Infinity;
 for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)
 for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){
  const W=[A[i][x],A[i][y],A[j][x],A[j][y]];
  if(W.every(z=>z>=0))min=Math.min(min,W.reduce((s,z)=>s+z,0));
 }
 const want=t*(6*m+9)+4*m+(r===1?Math.max(0,3-m):5);
 if(min<4*t+r||cost!==want||6*t<4*t+r)throw Error([t,m,r,cost,want,min]);
 tests++;
}
if(tests!==144)throw Error(tests);
console.log(tests);
~~~
