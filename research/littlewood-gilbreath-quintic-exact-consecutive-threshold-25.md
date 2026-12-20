# The quintic threshold is exactly 25 for consecutive seven-site boards

Every strictly increasing run of 25 values of a real polynomial of degree at most five on consecutive integers has a **consecutive** seven-site window whose absolute-difference triangle (starting with its six gaps) has a repeated or zero entry. At 24 sites there is a quintic for which all 18 consecutive windows pass. This sharpens [the general 27-site root-count bound](https://github.com/eliottcassidy2000/math/blob/209f1e402f2c6c10759a8da9bef3f1d80e948f56/research/nemenyi-gilbreath-quartic-exact-fourteen-site-threshold.md) by coupling the root positions of three signed rows. It concerns monotone polynomial data, not a proof about actual prime runs or the stronger threshold testing all subsets.

## The only possible covers at 25

Polynomials of degree ≤4 already have the asserted property: at most two roots in the second difference and one in the third spoil at most 2×4+3=11 starts; any remaining sign-safe seven-site board has a constant row. For exact degree five, normalize its second signed difference to the monic cubic P(x)=x³+b x²+c x+e. This normalization preserves which intervals see sign changes; the original first differences are positive by hypothesis. If a candidate window has no strict sign change in the signed rows 2,3,4, its absolute rows agree with their magnitudes, unless an earlier row already has a zero (itself a failure). The two entries of the fifth difference then agree in absolute value. An integer zero in any otherwise retained window is an immediate failure and cannot be charged as an extra spoiling interval, as in the quartic proof.

A strict change across n,n+1 in P, ΔP, Δ²P spoils an interval of starts ending at n, of length 4,3,2 respectively, clipped to the available starts. To spoil all 19 starts at N=25, the full inventory of three length-four intervals, two length-three, and one length-two is needed: omitting even the shortest leaves only 18. The total available length is 20. Their sorted intervals must be consecutive except for exactly one wasted position: one at either end, or one shared position between adjacent intervals. None can be contained in another, since that would waste at least two. Thus there are 60 orders times 7 placements of the one waste.

For a fixed schedule the cubic's signs alternate −,+ at the first root, +,− at the second, and −,+ at the third. Its forward difference, a quadratic with positive leading coefficient, has the opposite starting pattern; the second forward difference is linear with negative then positive sign. The resulting twelve endpoint inequalities are linear in b,c,e. Relaxing them to weak inequalities is already infeasible in all 420 cases. Any feasible set would be bounded: the monic cubic has three roots in the three disjoint closed intervals prescribed by its endpoints, so Vieta bounds its coefficients. A nonempty bounded polyhedron in three dimensions has a vertex given by three independent active rows. The following BigInt determinant replay checks every such vertex (no tolerance or floating point).

```js
function exact(N) {
 const W=N-6,total=20,l=[4,3,2],def=total-W,orders=[];
 function ord(a,left){if(!left.length){orders.push(a);return;}for(const j of new Set(left)){const i=left.indexOf(j);ord([...a,j],left.slice(0,i).concat(left.slice(i+1)));}}
 ord([],[0,0,0,1,1,2]);
 const allocations=[];
 function comp(a,d){if(a.length===6){allocations.push([...a,d]);return;}for(let j=0;j<=d;j++)comp([...a,j],d-j);}
 comp([],def);
 const det=([a,b,c],[d,e,f],[g,h,i])=>a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
 const forms=(k,x)=>k===0?[x*x,x,1,x*x*x]:k===1?[2*x+1,1,0,3*x*x+3*x+1]:[2,0,0,6*x+6];
 let tested=0,feasible=[];
 for(const O of orders)for(const D of allocations){
  let y=-D[0],counts=[0,0,0],H=[],bounds=[];
  for(let j=0;j<O.length;j++){
   const k=O[j],x=y+l[k]-1,s=(k===1?1:-1)*(-1)**counts[k]++;
   bounds.push([k,x]);
   H.push(forms(k,x).map(a=>BigInt(s*a)),forms(k,x+1).map(a=>BigInt(-s*a)));
   y+=l[k]-D[j+1];
  }
  if(bounds.some(([k,x])=>x<0||x+1>=N-(k+2)))continue;
  tested++;
  for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++){
   const rows=[H[i],H[j],H[k]];
   let d=det(...rows.map(h=>h.slice(0,3)));if(d===0n)continue;
   let p=Array.from({length:3},(_,u)=>det(...rows.map(h=>h.slice(0,3).map((x,v)=>u===v?-h[3]:x))));
   if(d<0n){d=-d;p=p.map(x=>-x);}
   if(H.every(h=>h[0]*p[0]+h[1]*p[1]+h[2]*p[2]+h[3]*d>=0n)){
    feasible.push({O,D,bounds,p:p.map(String),d:String(d)}); i=12;j=12;k=12;
   }
  }
 }
 return {N,tested,count:feasible.length,feasible:feasible.slice(0,8)};
}
console.log(exact(25)); // 420 schedules, zero feasible
```

## The 24-site witness

Start f(0)=0, f(1)=1000000 and prescribe

    Δ²f(i) = (4i−42)((4i−42)²−729) + i² + 2i + 3.

The resulting values satisfy all 18 consecutive seven-site checks. This witness is not an all-subset sharpness example: six of its 346,104 seven-subsets fail.

```js
const y=[0,1000000];
for(let i=0;i<22;i++){
  const u=4*i-42;
  y.push(2*y.at(-1)-y.at(-2)+u*(u*u-729)+i*i+2*i+3);
}
if(y.some((x,i)=>i&&x<=y[i-1]))throw Error("not increasing");
for(let i=0;i+7<=y.length;i++){
  let row=y.slice(i+1,i+7).map((x,j)=>x-y[i+j]),seen=new Set();
  while(row.length){
    for(const x of row){if(!x||seen.has(x))throw Error("bad board");seen.add(x);}
    row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
  }
}
```

The underlying move is to retain the common polynomial behind the three sign rows instead of granting each row an independent full root budget. In the [quintic and staircase archive](https://github.com/eliottcassidy2000/math/blob/8618343b5ced6ef5e998739667bfe0b06e7c84b7/research/weil-gilbreath-moment-chart-density-barrier-all-depths.md), this is the analogue of keeping the leading active digit before trying to certify signs. No conclusion on the prime-2 leading wall follows.
