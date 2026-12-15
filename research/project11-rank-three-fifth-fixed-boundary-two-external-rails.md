# Fifth fixed rank-three boundary: two external rails

For a fixed bank of distinct projective covectors in dimension three over F_q, let its distance be the minimum number of reads distinguishing the zero input from a nonzero input. The distance is the number of marks minus the maximum number on one projective line. After the [fourth boundary](https://github.com/eliottcassidy2000/math/blob/a4519813e77f629e6545035a6530b978fb226e58/research/project11-rank-three-fourth-fixed-and-general-fresh-finisher.md), the **fixed minimum at target distance q+4 is q+7 for every q≥7**. For q=3,4,5 it is q+8, and for q=2 the target is impossible. This is a local rank-three observer statement, not a claim about an actual Lean-selected covector or a new adaptive budget.

The lower bound q+7 for q≥3 is immediate: q+6 marks at distance q+4 would allow at most two per line. From one marked point the q+1 lines can then reach at most q+1 other marked points, too few. Fewer marks would not improve this. It remains to build a bank with line cap three.

## Two external lines

On an odd-field conic take two distinct external lines L,M. Remove their intersection from both, leaving q candidates per shore. Join candidates when their joining line is **not** a secant of the conic. Each candidate has degree at least (q−1)/2: at most (q+1)/2 of its q+1 incident lines contain two conic points, and the only line through it that does not end at an allowed opposite point is its own external rail. At most two conic points can occupy any line. Thus a K3,3 of allowed joins yields six safe extra marks: any line with three extras must be one of the two external rails, and every mixed pair meets at most one original point.

Count triples of neighbors of candidates on the first line. If no K3,3 exists each triple on the second line has at most two common neighbors on the first. Yet
```
q * binom((q−1)/2,3) > 2 * binom(q,3)
```
for every odd q≥23, as follows by dividing and simplifying. This supplies the bank.

For an even-field hyperoval choose two external lines the same way. No line meets a hyperoval in exactly one point (each line through one of its q+2 points contains exactly one other). A point off it is on (q+2)/2 secants and q/2 external lines, so the allowed-join minimum degree is q/2−1. This time a K3,2 suffices, giving five extra marks. Count pairs of neighbors: without such a biclique each pair has at most two common neighbors. The sufficient inequality
```
q * binom(q/2−1,2) > 2 * binom(q,2)
```
holds for q≥16. The existence of at least two external lines in both cases follows by counting secants and tangents from the nondegenerate conic or hyperoval; for the odd conic the external line count is q(q−1)/2, and for the hyperoval it is also q(q−1)/2.

For odd q=9,11,13,17,19 the replay supplies the actual two-rail additions. For q=7 and q=8 it checks arbitrary projective banks with 14 and 15 points; they need not arise from the rails. There is an independent classical [15-point (15,3)-arc in PG(2,7)](https://www.mdpi.com/2227-7390/9/5/486), consistent with using a 14-point sub-bank. The finite construction at q=8 uses F2[t]/(t³+t+1); the q=9 data use F3[t]/(t²+1).

## Small exceptions

At q=3, ten marks with cap three would need nine other marks along four lines through a selected point, at most two per line. Eleven arbitrary marks work with cap four. At q=4, the [10-point obstruction](https://github.com/eliottcassidy2000/math/blob/a4519813e77f629e6545035a6530b978fb226e58/research/project11-rank-three-fourth-fixed-and-general-fresh-finisher.md) excludes every larger cap-three bank as well. Twelve affine marks work with cap four.

At q=5, a hypothetical cap-three set of 12 has through each selected mark one bisecant and five trisecants (11 other marks along six lines); consequently there is no tangent, and the six bisecants pair the 12 marks. At an outside point let x₂,x₃ count the bisecants and trisecants through it. Then 2x₂+3x₃=12, so whenever x₂>0 it is at least 3. Any one bisecant has four outside points, at each of which it would meet at least two other bisecants. A second line can meet it only once, but there are only five other bisecants, contradiction. For the matching upper bound, take 13 affine points in four parallel rows of sizes 4,4,4,1. Every transversal line intersects at most four rows. This proves the claimed q+8. Over F2 the entire plane has only seven marks and line size three; any subset of ≥6 contains a line, so distance six is impossible.

## Exact small-bank replay

```js
function cap(q,S,complete){
 const p=q===8||q===4?2:q===9?3:q,r=q===8?3:q===9||q===4?2:1;
 const digs=x=>Array.from({length:r},(_,i)=>Math.floor(x/p**i)%p);
 const re=a=>a.reduce((s,x,i)=>s+((x%p+p)%p)*p**i,0);
 const A=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>re(digs(a).map((x,i)=>x+digs(b)[i]))));
 const M=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>{const x=digs(a),y=digs(b),v=Array(2*r-1).fill(0);for(let i=0;i<r;i++)for(let j=0;j<r;j++)v[i+j]+=x[i]*y[j];for(let j=v.length-1;j>=r;j--){const c=v[j];if(q===8){v[j-r]+=c;v[j-r+1]+=c;}else if(q===4){v[j-r]+=c;v[j-r+1]+=c;}else if(q===9)v[j-r]-=c;}return re(v.slice(0,r));}));
 const add=(a,b)=>A[a][b], mul=(a,b)=>M[a][b], neg=a=>A[a].indexOf(0), sub=(a,b)=>add(a,neg(b));
 const pts=[];for(let y=0;y<q;y++)for(let z=0;z<q;z++)pts.push([1,y,z]);for(let z=0;z<q;z++)pts.push([0,1,z]);pts.push([0,0,1]);
 const shape=Array.from({length:q},(_,t)=>[1,t,mul(t,t)]).concat([[0,0,1]],p===2?[[0,1,0]]:[]);
 const dot=(a,b)=>add(add(mul(a[0],b[0]),mul(a[1],b[1])),mul(a[2],b[2]));
 const cr=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];

 if(complete)S=shape.concat(S);
 if(new Set(S.map(String)).size!==S.length)throw Error("dup");
 return Math.max(...pts.map(l=>S.filter(v=>!dot(l,v)).length));}
const R=[[9,[[1,1,7],[1,4,7],[1,6,7],[1,3,8],[1,5,8],[1,8,8]]],[11,[[1,0,10],[1,1,10],[1,6,10],[1,3,2],[1,5,2],[1,7,2]]],[13,[[1,0,6],[1,3,6],[1,9,6],[1,2,5],[1,4,5],[1,6,5]]],[17,[[1,0,11],[1,2,11],[1,5,11],[1,9,10],[1,14,10],[1,15,10]]],[19,[[1,0,18],[1,1,18],[1,2,18],[1,12,14],[1,16,14],[1,17,14]]]];
for(const [q,S] of R)if(cap(q,S,true)!==3||S.length!==6)throw Error(q);
if(cap(7,[[1,2,2],[1,1,0],[1,2,1],[1,0,1],[1,0,0],[1,4,5],[1,1,3],[1,4,1],[1,0,2],[1,1,5],[0,1,6],[1,5,5],[1,2,3],[0,1,2]],false)!==3||cap(8,[[1,0,0],[1,0,1],[1,1,0],[1,1,1],[1,2,4],[1,2,5],[1,3,4],[1,3,5],[0,1,4],[0,1,6],[1,0,2],[1,1,2],[1,2,0],[1,7,1],[1,7,4]],false)!==3)throw Error("short fields");
```

The [March tournament metagraph audit](https://github.com/eliottcassidy2000/math/commit/9155ac5101d36aab20e25db50db16a9e8717fc0c) separates global geometry from a scalar H read; here the marked joins, not the two marginal degrees alone, certify the actual bank. [Ternary carries and integer port choices](https://github.com/eliottcassidy2000/math/commit/44d94b4e50ef8bfc463bdc6e6ae03f8cf3382e45) distinguish knowing a residue name from knowing its lift, while the [modulo-seven actual-gap wheel](https://github.com/eliottcassidy2000/math/blob/6f44280a930db589c46351510e2817756c0c7f7e/research/gilbreath_depth_five_exact_seven_wheel_span_thresholds.md) gives a complementary use of a complete incidence cover as an obstruction. Neither comparison changes access to named covector lift digits.
