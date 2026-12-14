# Double receiving-link count for nonregular graphs

Let a safe set contain no ambient maximal clique of size at least two, and call an edge free if it lies in no triangle. This is a restricted theorem for Erdős #151. The [regular two-neighborhood count](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65) counts two receiving links per clean exterior visitor. The new step is to retain the contribution when a receiving vertex is not a maximum-degree center, using the sender's degree-deficiency budget rather than discarding that receiver.

Let maximum degree d>=5, let M be the set of m degree-d vertices, and put U=n−d−1 and c=d²−2n+2. For v in M let t_v be its number of incident free edges and b_v the number of distinct outsiders with a free edge into N(v). Define
```
S = sum_(v in M) (t_v+b_v),
P = sum_(v in M) [min(t_v,2)(c+t_v+b_v) + max(t_v−2,0)((d−t_v) mod 2)].
```
A sufficient condition for some degree-d open neighborhood to extend to a safe (d+1)-set is
```
(d+1)S − P < m[2U−(d−1)c].
```
If for any v, c+t_v+b_v<0, its neighborhood already extends by the simple cross-edge count below. The theorem does not require regularity, arbitrary local bounded degree-deficiency, or that any free edge miss M.

For a simpler check, let d_M(x)=|N(x)∩M|. With f free edges, one has
```
S <= sum_(free xy) [d_M(x)+d_M(y)] <= 2df.
```
Thus if `2d(d+1)f < m[2U−(d−1)c]` the extension exists. When no free edge touches M one may replace 2d by 2(d−1). For (n,d)=(40,9), this allows six arbitrary free edges as soon as at least 31 vertices have degree nine, and seven from 36. If no free edge touches a degree-nine vertex, eight are allowed when at least 36 are degree nine. For (50,10) with all but one vertex degree ten, thirteen arbitrary free edges are permitted. These examples complement, rather than supersede, the nonregular placement-free five-edge benchmark and the sharper pure regular tests. At quadratic order and m proportional to n, the unrestricted placement allowance of this count is asymptotic to m/2.

## Proof: charge the missing receiver back to its sender

Assume no safe extension at any v in M. At v put F_v=G[N(v)], and write Δ_v for the sum over N(v) of d−deg(x). Its isolated sites are exactly the t_v incident-free-edge endpoints. Let Y_v=2e(F_v)−(d−t_v), the sum of degree excess over one on active link sites. A nonexceptional outsider must see a link edge (otherwise it safely extends N(v)); let E_v count exterior surplus over two at the ordinary outsiders and all incidences at exceptional outsiders. In particular E_v>=b_v. Counting all edges across the neighborhood boundary by their inside and outside ends gives
```
E_v = c+t_v+2b_v−Y_v−Δ_v,
Y_v+Δ_v <= c+t_v+b_v.
```
This also proves the quick negative-budget test. At least U−E_v outside visitors are clean (exactly two inside contacts, which form a link edge). Each such visit supplies two receiving-link wedges, one at each contacted site. As in the regular proof, for a receiving center in M they can be counted globally without repetition: the ordered induced wedge there recovers the sender and outsider. In the receiving link at a∈M, the count is at most (d−t_a−1)Y_a, by bounding each active degree by d−t_a−1 in the ordered-wedge sum. If there are no active sites the bound is zero as required.

A receipt at a low-degree site a∈N(v) may instead be counted at its sender v. Such a site must be active in F_v, and it can receive at most deg(a)−1−deg_(F_v)(a) exterior visits. This is at most d−3, and each such site contributes at least one to Δ_v. Thus the global receipt inequality is
```
2mU <= sum_(v in M) [2E_v +(d−t_v−1)Y_v +(d−3)Δ_v].
```
There is an optional extra rebate for a direct local computation: replace (d−3)Δ_v by the sum of exact exterior degrees of the active low-degree sites just displayed. The inequality discards only receipts whose receiving link has no maximizing-degree guarantee.

Insert the accounting identity for E_v. The variable coefficients become d−t_v−3 on Y_v and d−5 on Δ_v. They compete for one budget c+t_v+b_v. The larger coefficient is d−3−min(t_v,2), nonnegative for d>=5. Moreover Y_v is nonnegative and has parity d−t_v, so when t_v>2 at least (d−t_v) mod 2 units are forced into the smaller coefficient. The resulting summand is at most
```
(d−1)c +(d+1)(t_v+b_v)
− min(t_v,2)(c+t_v+b_v) − max(t_v−2,0)((d−t_v) mod 2).
```
Summing gives the reverse of the strict hypothesis.

Finally count the contacts per free edge xy. It contributes to t at each endpoint in M. A max center seeing it as a boundary edge is a neighbor of one endpoint other than the other endpoint, and it cannot be a common neighbor because the edge is free. Assign one edge to each exceptional outsider occurrence. For xy, the number of available max neighbors is at most d_M(x)+d_M(y) with its high endpoints subtracted; its t contributions put those endpoints back exactly once. This gives the sharper weighted contact bound. It is distinct from the [local collision budget](https://github.com/eliottcassidy2000/each-problem/blob/67f74f94a30491d9c6a922cd3a169d5c66a1cbef/erdos-151/local-free-endpoint-collision-budget.md), which exploits repeated inside endpoints but assumes no free edge touches a maximum-degree vertex.

The theorem only guarantees an open-neighborhood extension under the stated bounds; it does not prove unrestricted Erdős #151.

## Addendum: degree cut forces a numerical deficiency rebate

The [contact-budget refinement](https://github.com/eliottcassidy2000/math/commit/bb52b38885705fd8a572e453b720bf9510970f70) exploits the negative incidence terms for centers with t_v<=2. A further rebate comes from forcing an actual cut between the full-degree and deficient vertices. It gives the following sufficient thresholds under **arbitrary placement**:
```
(n,d)      free edges f     enough max-degree vertices
(40,9)           6                      26
(40,9)           7                      32
(40,9)           8                      38
(50,10)         12                      42
(50,10)         13                      46
```

Write L=V−M, l=|L| and Λ=e(M,L). Let J be the number of endpoints of free edges, counted with multiplicity, that lie in M. Under the no-extension assumption,
```
2d Λ − Λ²(1/m+1/l) >= 2ml − d(2f−J)   (l>0).
```
Indeed, sum common-neighbor counts over pairs (v,w) in M×L. The default lower contribution is two. An adjacent pair loses one from this default unless its edge is free, in which case it loses two. A nonadjacent pair loses one only if w is exceptional at v. There are Λ adjacent pairs. Each additional loss at a free adjacent pair or a nonadjacent exceptional pair can charge an oriented free edge xw with w in L. It accounts for at most d maximal centers: if x is high then d_M(x)+1<=d, with the extra one being the incident center itself; if x is low then d_M(x)<=d−1. Thus the lower sum is at least 2ml−Λ−d(2f−J). For the upper sum, a common neighbor a∈M with k_a low neighbors contributes k_a(d−k_a); a common neighbor z∈L with j_z high neighbors contributes at most j_z(d−1−j_z). Both k and j sum to Λ. Cauchy gives the displayed inequality.

There is also a uniform bound t_v<=T=floor((2f+c)/d) in a counterexample: at least 2(U−b_v) ordinary contacts land on the d−t_v active sites of exterior degree at most d−2, and b_v<=f−t_v. In the range T<=2, use the uncompressed link estimate after inserting Y_v<=c+t_v+b_v−Δ_v. Apart from m(d−1)c its sum is at most
```
(d+1)[2(d−1)f+J] − (c+3)J − (2−T)Λ.
```
Here the contact sum is at most 2(d−1)f+J, the term Σt_v(t_v+b_v) is at least J by integrality, and the low-receiver correction is at most −Σ(2−t_v)Δ_v<=−(2−T)Λ. The cut inequality therefore helps even if only the number of maximum-degree sites is known. The following exact integer replay checks every m from each displayed threshold to n. For l=0 use Λ=0; a J allowed by the relaxation but impossible in a regular graph only makes the test weaker.
```js
function test(n,d,f,m){
 const l=n-m,c=d*d-2*n+2,R=2*(n-d-1)-(d-1)*c,t=Math.floor((2*f+c)/d);
 if(t>2)throw Error("out of range");
 let worst=-Infinity;
 for(let J=0;J<=Math.min(2*f,m*t);J++){
  let L=0;
  const target=2*m*l-d*(2*f-J), upper=d*Math.min(m,l);
  if(l){while(L<=upper && (2*d*L-target)*m*l<n*L*L)L++;if(L>upper) continue;}
  // -J also follows from sum t_v^2 >= J, rather than only Jensen.
  const C=2*(d-1)*f+J;
  const bound=(d+1)*C-(c+3)*J-(2-t)*L;
  worst=Math.max(worst,bound);
 }
 return worst < m*R;
}
for(const [n,d,f,lo] of [[40,9,6,26],[40,9,7,32],[40,9,8,38],[50,10,12,42],[50,10,13,46]])
 for(let m=lo;m<=n;m++)if(!test(n,d,f,m))throw Error([n,d,f,m]);
```
