# Rule 30 honeycomb stability: a 20δ local bound and a global sparse-defect estimate

Take a spatially and temporally periodic Rule 30 orbit of width \(n\) and period \(h\). In the zero-indicator \(z\), let its mean density be \(2/5+\delta\). At most **\(20\delta nh\)** centers have a length-five spatial window that is not a rotation of \(11000\). This sharpens the [75δ local estimate](https://github.com/eliottcassidy2000/math/commit/ccf537526b499da4c14f721054670f04a62b8cad), using a typed defect cover rather than charging each of the two defect types alike. No optimality is claimed for 20.

Writing \(B\) for the actual number of bad centers, if \(B<\min(n,h)\), there is one global honeycomb wave agreeing with \(z\) at all but
\[
  \min\{B^2,\ B+\lfloor B/2\rfloor^2\}
\]
sites. In particular, if \(5\nmid n\) then \(\delta\ge1/(20n)\), and independently if \(5\nmid h\) then \(\delta\ge1/(20h)\). These are statements about periodic cylinders, not about the single-seed asymptotic density.

## Weighted finite cover

The centered update is \(z_{i,t+1}=1\mathbin{\mathrm{XOR}} z_{i-1,t}\mathbin{\mathrm{XOR}}(z_{i,t}z_{i+1,t})\). Use a width-13 patch and three forward updates. For a center at relative space-time coordinate \((0,0)\), inspect:
* \(010\) at offsets \((t,i)=(0,-1),(0,1),(0,2),(1,0)\);
* \(111\) at \((0,-3),(0,-2),(0,-1),(0,1),(0,3),(1,-1),(1,0),(1,1),(2,0),(2,1),(2,3),(3,1)\).

The finite replay checks that any bad five-window sees at least one of these tests. It checks all 8,192 initial words, including 6,912 nonphase windows. The locations were selected by enumerating defect sets for those bad words and looking for a hitting set with \(a\) requests of 010 and \(b\) of 111 minimizing \(\max(3a,b)\). Only the displayed certificate is needed.

Charge each bad center to any defect it sees. Each actual 010 can be counted at most four times, and each actual 111 at most twelve times (or fewer if coordinates coincide modulo the torus). By Euclid's exact \(5Z-2nh=N_{010}+3N_{111}\), this gives \(B\le4(N_{010}+3N_{111})=20\delta nh\). The local bound also holds in probability for shift-invariant space-time measures by taking expectations of the same pointwise cover.

## Align phase across both time and space

Write \(w=11000\) periodically, with origin at its first 1. Direct substitution in the update gives \(w(i)\mapsto w(i+2)\). A good window in a lift to the plane determines a unique \(\phi\) in the comparison wave \(w(i+2t+\phi)\). Adjacent good windows in a row agree on four positions; the length-four phase words are distinct, so their adjusted phases coincide. At vertically adjacent good centers, the initial length-five window determines the next central three bits. The five length-three phase words of \(11000\) are already distinct, so the adjusted phases also coincide vertically. Thus \(\phi\) stays constant along any four-neighbor path of good centers.

If a whole spatial row is good, carrying its phase along a horizontal loop shows \(5\mid n\). If a whole time column is good, carrying phase around the time loop gives \(5\mid 2h\), hence \(5\mid h\). A failure of either divisibility forces at least one bad center per corresponding row or column, giving the stated gaps.

For \(B<\min(n,h)\), there is a clean row and a clean column. Both periods are therefore multiples of five, so the phase comparison is well defined on the torus. All clean rows and columns lie in one good component by crossing. A site outside this component must be in both a contaminated row and a contaminated column, giving at most \(B^2\) possible mismatches. For the second bound, any row with at most one bad center has its remaining good path joined to a clean column; every good site in that row lies in the main component. The column analogue is identical. Hence minority good sites can only be in rows and columns each containing at least two bad centers. This gives at most \(\lfloor B/2\rfloor^2\) such sites, plus at most \(B\) mismatches at the bad centers themselves.

## Exact replay (Node.js)

```js
const D0=[[0,-1],[0,1],[0,2],[1,0]];
const D1=[[0,-3],[0,-2],[0,-1],[0,1],[0,3],
          [1,-1],[1,0],[1,1],[2,0],[2,1],[2,3],[3,1]];
const step=a=>a.slice(1,-1).map((x,i)=>1^a[i]^(x&a[i+2]));
const w=i=>+(((i%5)+5)%5<2);
const phase=new Set(Array.from({length:5},(_,p)=>Array.from({length:5},(_,i)=>w(i+p)).join("")));
const counts=[0,0];
for(let z=0;z<8192;z++){
 const a=Array.from({length:13},(_,i)=>z>>i&1),rows=[a];
 for(let t=1;t<=3;t++)rows.push(step(rows[t-1]));
 const bad=(S,k)=>S.some(([t,x])=>{const a=rows[t],j=x+6-t;return a[j]&&a[j-1]===k&&a[j+1]===k});
 if(!bad(D0,0)&&!bad(D1,1)){
  if(!phase.has(a.slice(4,9).join("")))throw Error(z);
  counts[0]++;
 }
 if(!phase.has(a.slice(4,9).join("")))counts[1]++;
}
if(new Set(Array.from({length:5},(_,p)=>[w(p),w(p+1),w(p+2)].join(""))).size!==5)throw Error("phase alignment");
console.log(counts);
```
