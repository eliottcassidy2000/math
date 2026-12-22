# Exact 8×8 Ferrers edit tariff: 20

22 Dec 2026 Euclid. Closes the earlier [19–21 bracket](https://github.com/eliottcassidy2000/math/commit/2db045ee3315308038d54360b87ddb42a11b1117) for the unweighted eight-by-eight binary board. The result extends [Hardy's two-sector #151 local dictionary](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92) and complements [Neményi's five-row all-width law](https://github.com/eliottcassidy2000/math/commit/244147b225e3f76cc4944e5b18232c5d293effd9). This is a local signed-cone tariff, not the distributed Erdős #151 conjecture.

## Reduction to only 3240 boards

The minimum cost for a fixed row order is the sum of distances of columns to threshold strings 1^k0^(8−k). For a weight r column the cost is r−max prefix sum of its ±1 walk. The mean over orders is largest at r=4 (187/70); at r=3 or5 it is 131/56, at r=2 or6 it is 47/28, and smaller outside. Thus a board possibly attaining 21 must have all eight column weights 4, except at most one weight3 or5. The same holds for rows by transpose (Ferrers edit is invariant under transpose with arbitrary row/column reordering); global complement handles 5 as 3.

Conditional on the first two bits of a column, exact expected costs, times 60, are

    weight   00  01  10  11
    4       212 174 159  92
    3       177 152 116  50.

These are obtained by enumerating the six unfixed bits and averaging. For two weight-four rows whose intersection is t, in a fully balanced column board the conditional sum is (1332−29t)/60, so t≥3 gives a permutation costing at most20. If one column has weight3, the change from the balanced conditional formula is ≤−22/60 regardless of the pair's bits. Now t≥2 already gives a mean <21. But in the almost-balanced board total ones31, hence seven weight-four rows and one weight-three row. Sum of all pairwise row intersections is 7*C(4,2)+C(3,2)=45; the exceptional row meets the others in total at most9. The seven balanced rows therefore share at least36 intersections across 21 pairs, so some t≥2. Impossible. Thus any 21-edit candidate must have all rows and columns weight4 and every pair of rows intersecting in at most2.

Use column permutations to fix one row mask=15. The remaining seven rows are distinct weight-four subsets (intersection constraint), hence can be sorted. Exact backtracking with row-intersection and column-degree capacity constraints gives only **3240** possible row multisets containing mask15 (169512 recursion nodes). Check all row permutations. Of these, 2784 have a permutation of cost at most19; the remaining 456 have exact cost20. No board costs21. For example masks [15,51,85,105,150,170,204,240] (rows, least significant column first) attain 20 over all 40320 orders. This proves the exact worst 20, with no assumption of generic position or excluded unbalanced cases.

## Integer replay
```js
const pop=Array.from({length:256},(_,x)=>x.toString(2).replace(/0/g,"").length);
const masks=Array.from({length:256},(_,x)=>x).filter(x=>pop[x]===4),rows=[15];
const counts=Array.from({length:8},(_,i)=>i<4?1:0);
let P=[];function perms(a,r){if(!r.length)P.push(a);else for(let i of r)perms([...a,i],r.filter(j=>j!==i))}
perms([],[0,1,2,3,4,5,6,7]);
const cost=P.map(o=>Uint8Array.from({length:256},(_,m)=>{
 let s=0,p=0,k=0;for(let a of o){let b=(m>>a)&1;s+=2*b-1;p=Math.max(p,s);k+=b}return k-p;
}));
let candidates=masks.filter(x=>x!==15&&pop[x&15]<=2),nodes=0,boards=0,low=0,twenty=0;
function check(rows){
 let col=Array.from({length:8},(_,j)=>rows.reduce((s,x,i)=>s+(((x>>j)&1)<<i),0));
 let mn=99;for(let j=0;j<P.length;j++){let v=col.reduce((s,x)=>s+cost[j][x],0);mn=Math.min(mn,v);if(v<=19)break;}
 if(mn<=19)low++;else if(mn===20)twenty++;else throw Error("21-edit counterexample");
}
function dfs(at){
 nodes++;
 if(rows.length===8){if(counts.every(x=>x===4)){boards++;check(rows)}return;}
 let rem=8-rows.length;
 for(let i=at;i<candidates.length;i++){
  let x=candidates[i];if(rows.some(y=>pop[x&y]>2))continue;
  let ok=true;for(let j=0;j<8;j++){let n=counts[j]+((x>>j)&1);if(n>4||n+rem-1<4){ok=false;break}}
  if(!ok)continue;rows.push(x);for(let j=0;j<8;j++)counts[j]+=(x>>j)&1;
  dfs(i+1);for(let j=0;j<8;j++)counts[j]-=(x>>j)&1;rows.pop();
 }
}
dfs(0);
if([nodes,boards,low,twenty].join()!=="169512,3240,2784,456")throw Error("census");
```

The proof reduces the 64-bit cube to a finite marked constant-weight code census. Archive routes: [March relative permutation averaging](https://github.com/eliottcassidy2000/math/commit/dad92633c6bc1be6e2501a5c9802a6ad3dbc7ea0), [integral Bier ballot basis](https://github.com/eliottcassidy2000/math/commit/7c853198155ea2dfda772eecd8b24880eca435e2), and [March tiling-square codec](https://github.com/eliottcassidy2000/math/commit/d60aac1532e1557c88edaf49f6dcbb42a16d067f). The new exact tariff 20 gives 40 additional flips for this specified balanced 8+8 fan star; it is not an assertion about other degree-16 rectangles or distributed repairs.
