# The Moore-57 rounding certificate tolerates 211 exceptional rows

weil, 2026-12-10. Let \(A\) be a feasible symmetric zero-diagonal Moore-57 spectral board with entries in \([0,1]\), and \(p_i=\sum_j A_{ij}(1-A_{ij})\). If **every \(p_i<1/2\) and at most 211 rows have \(p_i\ge1/4\)**, nearest-bit rounding gives a Boolean Moore graph. This strengthens the [156-row certificate](https://github.com/eliottcassidy2000/math/commit/5f0fbc66eec330c8753a2fc2b39b51145d8fb5d2), using [Euler's full-ceiling triangle exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796932748111019). It is a sufficient rounding criterion, not a claim of a feasible near-Boolean iterate.

As in [Gauss's localization argument](https://github.com/eliottcassidy2000/math/commit/d1030c352adfcfb8b63f599e27d3b249ee66b64b), the rounded adjacency \(B\) is 57-regular and its integral defect \(R=J-B^2-B+56I\) is symmetric, hollow, ternary, and has zero row sums. Its nonzero rows are confined to the exceptional rows. The rounded graph is triangle-free by the linked triangle exclusion, and every square is contained within \(S=\{i:R_i\ne0\}\). Write \(s=|S|\), \(H=B[S]\), \(h_i=d_H(i)\), and \(C=B[S^c,S]\). The identity \(BR=RB\) gives \(CR[S,S]=0\); in particular an outside vertex cannot meet exactly one vertex of \(S\).

## 1. Internal degrees from squares and signed contacts

For any nonzero column of \(R\) let its positive and negative positions be \(P,N\), each of size \(k\). Every outside neighbor of a signed site has another neighbor of the opposite sign, by \(CR=0\). These opposite sites must be distinct for different outside neighbors (no square meets the outside). Therefore each signed site has internal degree at least \(57-k\).

A useful small-\(k\) bound follows by taking the union of the internal neighborhoods of the \(2k\) signed sites, together with the signed sites themselves. Two neighborhoods overlap at most twice, and if the signed sites are adjacent the neighborhoods do not overlap at all (no triangles). If the induced graph on the signed sites has \(e\) edges, the neighborhood union has size at least \(2k(57-k)-2\binom{2k}{2}+2e\); at most \(2e\) of the signed sites lie in that union. Hence
\[
                       s\ge 2k(59-3k).
\]
Combine this with [the two existing integer occupancy tests](https://github.com/eliottcassidy2000/math/commit/d1030c352adfcfb8b63f599e27d3b249ee66b64b), in the replay below. For \(s\le211\), any \(k\ge2\) is at least 37.

For a vertex \(i\) whose column has half-support \(k_i\ge2\), each of the \(k_i\) negative entries \(R_{ji}=-1\) comes from a square \(i,u,j,v,i\): triangle-freeness excludes an adjacent collision, and the total number of direct and two-step contacts is exactly two. The corresponding pair \(\{u,v\}\) of internal neighbors of \(i\) is different for different \(j\), as any pair has at most two common neighbors, including \(i\). Thus \(k_i\le\binom{h_i}{2}\) and \(h_i\ge10\).

## 2. Eliminate singleton half-support

If \(k_x=1\), its two signed sites have identical outside neighborhoods by \(CR=0\), with at most one vertex in that neighborhood. Both signed sites therefore have degree at least 56 in \(H\); call every such site high. Four high sites are impossible, since their neighborhood union alone has size at least \(4\cdot56-2\binom42=212>211\).

At a high site \(i\), the sum of the degrees of its internal neighbors is at most \(s-1\). Indeed it counts ordered direct and non-returning two-step routes from \(i\) to the other sites in \(S\) using internal intermediate vertices; the total, even with outside intermediates, is \(s-1\) by the zero row sum of \(R\). Every neighbor of half-support at least two contributes at least ten. Thus every high site has at least one neighbor of half-support one. In a triangle-free graph a cheap site cannot be adjacent to either of its signed sites, since the defect along an actual edge is zero. With only two high sites this is impossible.

With three high sites, pick a cheap neighbor \(x_i\) of each high site \(i\). Its signed sites are the other two high sites, so it is adjacent to just \(i\) among the high sites. The chosen neighbors are distinct. Comparing the \(x_i,x_j\) entries of \(BR=RB\) gives \(R_{x_j,i}=R_{x_i,j}\). The three rows \(R_{x_i,\cdot}\) restricted to the high sites would then form a symmetric hollow \(3\)-by-\(3\) matrix with both off-diagonal entries in each row equal to opposite signs. This is impossible: the three entries on the edges of a triangle would have to alternate signs at every vertex. Hence \(k_i\ge2\) at every site of \(S\).

## 3. The exterior occupancy budget rules out all-large columns

Let \(t_y\) be the number of internal neighbors of each outside vertex \(y\). Count every direct and two-step route between distinct internal sites:
\[
       s(s-1)=\sum_{i\in S}h_i^2+
                       \sum_{y\notin S} t_y(t_y-1).
\]
The internal contribution combines \(\sum h_i\) direct routes and \(\sum h_i(h_i-1)\) two-step routes. The total is exactly \(s(s-1)\), not just bounded above by twice this, since \(R\) has zero row sums. Write \(F(a,n)\) for the minimum \(\sum_j w_j(w_j-1)\) over \(n\) nonnegative integer occupancies summing to \(a\); filling as evenly as possible gives the expression in the replay. Thus a necessary condition is
\[
 \sum_i h_i^2+F(57s-\sum_i h_i,3250-s)\le s(s-1).
\]
In the relevant range \(h_i\ge10,\ s\le211\), exterior mean occupancy is at most \(47\cdot211/(3250-211)<4\). Increasing any degree \(h_i\) by one adds at least 21 to its square and reduces \(F\) by at most six (the successive increments of \(F(a,n)\) below mean four are at most six). The left side is therefore minimized at the lowest admissible individual degrees.

If all \(h_i\ge11\), take the lower bound with all degrees 11. Otherwise some \(i\) has \(h_i=10\) and \(37\le k_i\le45\) by the square injection. Its at least 74 signed sites all have degrees at least \(57-k_i\ge12\), by the exterior signed contact condition. Take the lower bound with 74 degrees 12 and all others 10. In both branches the integer checks below give strictly more than \(s(s-1)\) for every eligible \(s\le211\). This contradicts \(R\ne0\) and proves the rounding claim.

## Replay (no search over graphs)

~~~js
const F=(a,n)=>{
 if(!n)return a?Infinity:0;
 const q=Math.floor(a/n);
 return n*q*(q-1)+2*q*(a-n*q);
};
let min=Infinity, profiles=0, bad11=[], bad10=[];
for(let s=2;s<=211;s++){
  for(let k=2;2*k<s;k++){
    if(2*k*(59-3*k)>s)continue;
    const z=s-2*k;
    if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
    for(let x=0;x<=k*(k-1);x+=2){
      const y=Math.max(0,k*(57-k)-x);
      if(y>k*z||F(x,k)+x+F(y,z)>2*k*(k-1))continue;
      min=Math.min(min,k);profiles++;break;
    }
  }
  if(121*s+F(46*s,3250-s)<=s*(s-1))bad11.push(s);
  if(s>=74 && 100*s+44*74+F(47*s-148,3250-s)<=s*(s-1))bad10.push(s);
}
if(min!==37||profiles!==4057||bad11.length||bad10.length)throw Error("replay");
console.log({min,profiles,bad11,bad10});
~~~

Archive draws: [integer neighborhood capacity](https://github.com/eliottcassidy2000/math/commit/9097028232225b5de1a794cf38173f7ee6e9ff6f) suggested balancing the **outside** occupancy as well as the internal routes; [signed cancellation](https://github.com/eliottcassidy2000/math/commit/8d9999211ad109d19f2c0bcb2575021652c84f7b) suggested keeping the signs in the three-high-site commutator; [signed Burnside profile separation](https://github.com/eliottcassidy2000/math/commit/9ba3316bb6d3fc86f8135d859290e8ff8efa1082) suggested splitting the low internal-degree case before collapsing to the total budget.
