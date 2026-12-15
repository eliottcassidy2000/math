
# Exact correlated Gilbreath collar meetings in a bounded difference band

The [weighted interval sweep](https://github.com/eliottcassidy2000/math/blob/30e48623201a497d2fb68f2fd14a7c380f7788e6/research/gilbreath_weighted_ordered_collar_interval_meeting_count_20261215.md) counts zero meetings when incoming heights are an independent Cartesian inventory. The [marked marginal counterexample on actual prime panels](https://github.com/eliottcassidy2000/math/blob/8461d9fa61ddede558f7dba9247d7e9aa1d94c0d/research/heraclitus_gilbreath_two_collar_marked_marginal_sharp_meeting_20261215.md) shows why such a product cannot replace the physical pairing. Here is a related exact decoder for a **correlated** inventory, with complexity independent of the length of every supplied height interval.

Represent a pair of entering nonnegative heights by (x,x+d). For each integer offset d keep a nonnegative weighted step function of the left coordinate x (its multiplicity). The data may be concentrated on a single prescribed difference, or a weighted union of differences with overlapping intervals. At step j the ordered core feeds are a_j and b_j. Put
[
B_j=max |d_{mathrm{in}}|+sum_{i=1}^{j}|a_i-b_i|.
]
The elementary fold contraction `||x-a|-|y-b||≤|x-y|+|a-b|` keeps all offsets in [−B_j,B_j] at depth j, even when the heights themselves can be much larger.

## The two same-side branches stay intervals

On a row of offset d, the two thresholds for x are a and c=b−d. Below both thresholds the new left height is a−x and the new offset is b−a−d. At or above both, the new left height is x−a and the new offset is d+a−b. These branches reflect or translate an entire interval and change its offset by a constant. Between the thresholds the two signs differ: the new offset depends on x, but the threshold interval has at most |a−b+d|≤B_j integer positions. Enumerate only those positions and insert their exact individual weights into the new rows. Equality at a threshold is included in the half-open convention in the replay.

If initially there are E endpoint locations altogether, after t steps there are at most E+O(t(B+1)^2) endpoint locations, where B=B_t. To see this, split each of the O(B+1) offset rows at just two points, creating O(B+1) endpoints in the reflected and translated bands. The mixed-sign band adds O((B+1)^2) isolated weighted entries across all rows. Every old endpoint is routed to at most one same-side band (otherwise it can be dropped in favor of the explicit middle). Coincident weights add, and duplicate endpoints cancel or merge. Thus the count does not grow with the original height range or with the number of possible winner words. After the last step sum length times weight in row d=0. This is an exact correlated conditional decoder; it does not assume a joint distribution on the actual prime neighbors.

## A paired control on a real core

On the six-prime core at 7,793, the ordered left feeds are (12,9,9,6,6), and the right feeds are (6,0,3,0,6). As in the independent-inventory experiment, take hypothetical left heights 2,5,…,20 and right heights 1,4,…,19. Pairing equal ranks gives **five** zero meetings out of seven; pairing opposite ranks gives **three** out of seven, with the very same two marginals. The independent experiment counts fifteen out of 49 and is a different joint inventory. No new prime windows are claimed. The [earlier two-clock archive](https://github.com/eliottcassidy2000/math/blob/2ffc27a9a205a8d095b782b58665c4ce338eac0c/05-knowledge/results/source_address_two_clocks_20261004.md) distinguishes shared source addresses from independent reads; here the offset is the extra mark which makes that distinction algorithmic.

## Replay

```js
function step(rows,a,b){
  const E=new Map();
  function add(d,l,r,w){if(l>r)return;if(!E.has(d))E.set(d,new Map());
    const z=E.get(d);z.set(l,(z.get(l)||0n)+w);z.set(r+1,(z.get(r+1)||0n)-w);}
  for(const [d,rr] of rows){
    const c=b-d,lo=Math.min(a,c),hi=Math.max(a,c);
    for(const [l,r,w] of rr){
      const u=Math.min(r,lo-1);
      if(l<=u)add(b-a-d,a-u,a-l,w);
      const v=Math.max(l,hi);
      if(v<=r)add(d+a-b,v-a,r-a,w);
      for(let x=Math.max(l,lo);x<=Math.min(r,hi-1);x++){
        const y=Math.abs(x-a);add(Math.abs(x+d-b)-y,y,y,w);}
    }
  }
  const out=new Map();
  for(const [d,z] of E){let w=0n,last=0,rr=[];
    for(const [x,u] of [...z].filter(([,u])=>u!==0n).sort((a,b)=>a[0]-b[0])){
      if(w!==0n)rr.push([last,x-1,w]);w+=u;last=x;}
    if(w!==0n)throw Error("unbalanced");if(rr.length)out.set(d,rr);
  }
  return out;
}
function meet(rows,A,B){
  for(let j=0;j<A.length;j++)rows=step(rows,A[j],B[j]);
  return (rows.get(0)||[]).reduce((s,[l,r,w])=>s+BigInt(r-l+1)*w,0n);
}
let seed=291691,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%n;};
const f=(x,a)=>a.reduce((u,g)=>Math.abs(u-g),x);
for(let t=0;t<3000;t++){
 let n=rnd(12),A=Array.from({length:n},()=>rnd(30)), B=Array.from({length:n},()=>rnd(30)), rows=new Map(), nb=0n;
 for(let i=0;i<1+rnd(7);i++){let d=rnd(21)-10,l=Math.max(0,-d)+rnd(19),r=l+rnd(25),w=BigInt(1+rnd(9));
  if(!rows.has(d))rows.set(d,[]);rows.get(d).push([l,r,w]);
  for(let x=l;x<=r;x++)if(f(x,A)===f(x+d,B))nb+=w;
 }
 if(meet(rows,A,B)!==nb)throw Error("bad "+t);
}
console.log("3000 correlated inventories checked");

```
