# Exact span-eight noisy readout on the second Gilbreath anchor

At the [3,952-gap second anchor](https://github.com/eliottcassidy2000/math/blob/9235604c5764d0f0bd2f65038ce26fe23374d23b/research/gauss-gilbreath-second-anchor-exact-clean-span-readout.md), the normalized apex is the XOR of the parities of 124 runs of eight gaps. Their endpoint pairs are (8+32i,16+32i), 0≤i<124. Allow physical interval reads of span at most eight and individual endpoint parities, without repeats or duplicate linear observations. Put m=124 and k=2h+1 for h silent lies. The exact fixed budgets are:

| Silent lies h | Minimum extra endpoints | Exact fixed reads |
|---:|---:|---:|
| 0–4 | 0 | (2k−1)m |
| 5 | 2 | 2,977 |
| 6 | 4 | 3,969 |
| 7 | 6 | 4,961 |
| ≥8 | impossible | impossible |

For 5≤h≤7 the general expression is (2k−1)m+2(k−9)m−(m−1). Extra right endpoints beyond the stated minimum cannot improve it. The original prime-2 wall still requires no appended reads. These are parity-read costs on the certified synthetic apex, not a claim about actual prime uncertainty.

## Lower bound: degree and the two fringe cuts

Use the endpoint measurement graph, with one known root for endpoint parity. Every cut with an odd number of marked endpoints must contain at least k selected edges. Thus singleton cuts force at least 2km−m edges incident to target vertices: each pair can share its direct edge, and different pairs have no edge between their marked vertices.

For h≥5, also take the two cuts [a−8,a] and [b,b+8] about every pair a,b, restricted to available unknown vertices. Each contains one marked endpoint. At most nine of their crossing edges can be incident to any marked vertex: the direct a--b edge, seven edges from the given marked endpoint to the internal run endpoints and its root spoke. No other marked vertex can reach these cuts except the opposite endpoint across the direct edge. So each cut needs at least k−9 extra edges, not incident to any marked vertex. A new edge can serve two such cuts only when it joins the rightmost fringe of a run to the leftmost fringe of the next run. They are exactly eight apart, so there is only one shared edge per adjacent pair of runs, and none can serve three cuts. This forces at least 2(k−9)m−(m−1) further reads.

At the rightmost marked endpoint, at most 8+min(8,ℓ)+1 answers can change if there are ℓ extra endpoints, so ℓ≥max(0,k−9). At the first marked endpoint there are only 16 distinct changing answers, because endpoint zero is known and gives no second copy of a direct endpoint read. Thus h≥8 is impossible even adaptively: the two endpoints assignments differing there have a common full transcript after at most h lies on either side.

## Matching the cuts with whole-target parity packets

For the first nine disjoint whole-target packets use the direct read per run and the eight two-edge paths per run through the seven internal vertices and the known root. If k≤9 use the direct packet and any k−1 of the others, achieving (2k−1)m. Every packet is itself a T-join and reports the target XOR.

If k>9, use all nine of these packets. For one additional packet take the two outermost fringe edges at every run, using distance eight except at the first left and last right endpoints (there use an available positive fringe within distance eight). Join each interior right fringe to the next left fringe with the unique span-eight bridge. Close the first and last fringes with their root spokes. This is a whole-target T-join of size 3m+1 rather than 4m. For each remaining packet choose two distinct unused fringe vertices at every run and connect them to the root, costing 4m each. The boundary has enough distinct fringes because k−9≤6 and the right lookahead is at least k−9. No edge is reused. The majority of the k packet outputs corrects h lies, giving equality in the cut bound.

## Endpoint replay

```js
const N=8974456,w=3952,d=N+w-1,T=[];
let on=false;
for(let i=1;i<=w;i++){
 const next=((N+i-1)&d)===N+i-1;
 if(next!==on)T.push(i-1);
 on=next;
}
if(on)T.push(w);
if(T.length!==248||T.some((x,i)=>x!==8+32*(i>>1)+8*(i&1)))throw Error("support");
const m=T.length/2;
const budgets=[5,6,7].map(h=>{const k=2*h+1;return (2*k-1)*m+2*(k-9)*m-(m-1);});
if(budgets.join()!=="2977,3969,4961")throw Error("budget");
console.log(budgets);
```
