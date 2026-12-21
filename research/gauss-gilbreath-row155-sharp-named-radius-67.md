# Sharp named-budget radius on Gilbreath row 155

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/3dfd853c9867c11d2b1a501cfa88a8eea4c29e1b/research/heraclitus-gilbreath-row155-six-named-distance-budgets.md) reduces distinct balanced read deletions near distance 3030 to a matching on six weak-pair budgets. Write S for their sum, Q for their maximum, and N=min(floor(S/2),S−Q). His formula 5982−N holds through N=45. **It holds for all N≤67, and 67 is the sharp universal radius.** At N=68 put the entire allowance on any two weak pairs from the same anchored triple. The optimal read count is still 5915, not 5914. In fact if only such a pair of allowances is nonzero, the exact saving from 5982 is min(67,s_i,s_j) at every height.

## Lifting the matching

Delete the 22 masks missing all six weak pairs. For every other pair, its residual headroom above 3030 is either 46 (12 pairs), 48 (8 pairs), or at least 70. Only the first two layers matter for N≤67. The eight middle pairs compare each of four A-labels with the two anchors 0 and 8. This is why tracking the actual named labels, not just the histogram of distances, helps.

Take a maximum stub matching of size N as in Heraclitus. For each two-label type t write n_t for its multiplicity. In that class the 12 critical separation bits have exactly two complementary patterns. This splits each class into two buckets. Keep A-pattern separately.

* Same-triple type (six classes): bucket sizes are 21 and 106. In the smaller bucket each two-subset of A occurs once and the other 15 masks have all four A-bits set. In the larger each two-subset occurs 15 times. Both anchors are zero. Choose r=min(21,floor(n_t/2)) from the small bucket, using two-subsets first, and n_t−r from the large bucket using only two-subsets.
* Cross-triple type (nine classes): the buckets have 132 masks each, including at least 20 of each A two-subset. The anchors are opposite. Choose complementary pairs of critical signatures and complementary A two-subsets, then if needed one extra with any specified A two-subset. There are enough available pairs even at n_t=67.

For the 46 layer, if no same-triple class has n_t>42, every row loses at most Σ ceil(n_t/2)≤(67+15)/2=41. When one same-triple class has n_t>42, it contributes at most n_t−21; all remaining classes contribute at most their total size. The loss is then ≤N−21≤46.

For the 48 layer, in every same-triple bucket, choose its two-subsets in complement pairs, with at most one unpaired two-subset freely chosen. Across buckets, again choose the leftover two-subsets in complement pairs. If L is the number of chosen all-four masks across same-triple classes, this bounds every middle row’s same-triple loss by ceil((N_same+L)/2). Since max(0,r−6)≤5n_t/14, we have L≤23. In the cross-triple classes the balanced pairs lose one each at every middle row; the leftovers can again be chosen with complementary A supports. Their total contribution is ≤ceil(N_cross/2), also when the 0 and 8 anchor signs are opposite. Thus the middle loss is at most ceil((N+L)/2)+1≤46, below 48. All remaining headroom is at least 70, so the lift succeeds.

## Sharpness and all heights on the two named budgets

With nonzero budget on only two same-triple labels, each nonfree deletion must have exactly those two weak bits set. At a critical coordinate where its majority pattern is 1, at most 46 more such deletions are possible after all free deletions; the minority bucket gives at most 21. If some free masks are not deleted, this can give at most one extra unit at that coordinate per free read kept, so it cannot improve the net saving. This proves the cap of 67, and the construction above attains it. The two patterns are the local overlap register; retaining the four-bit middle layer is precisely what makes the matching lift. This is finite, not a claim of prime renewal.

## Exact inventory replay

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const weak=[[8,6],[8,18],[8,19],[0,10],[0,13],[0,14]], A=[2,3,4,5];
const par=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
const B=Array.from({length:32768},(_,i)=>i).filter(m=>C.reduce((s,x)=>s+par(x&m),0)===10);
const G=Array.from({length:64},()=>[]);
for(const m of B)G[weak.reduce((s,[i,j],k)=>s|(par(m&(C[i]^C[j]))<<k),0)].push(m);
if(B.length!==6004||G[0].length!==22||weak.reduce((s,[i,j])=>s^C[i]^C[j],0))throw Error("weak frame");
const pairs=C.flatMap((x,i)=>C.slice(0,i).map((y,j)=>[i,j,x^y])).filter(([i,j])=>!weak.some(([s,t])=>i===Math.max(s,t)&&j===Math.min(s,t)));
const h=([,,x])=>B.reduce((s,m)=>s+par(m&x),0)-G[0].reduce((s,m)=>s+par(m&x),0)-3030;
const lo=pairs.filter(p=>h(p)===46), mid=pairs.filter(p=>h(p)===48);
if(lo.length!==12||mid.length!==8||pairs.some(p=>h(p)!==46&&h(p)!==48&&h(p)<70))throw Error("headroom");
if(mid.some(([i,j])=>!(A.includes(i)&&[0,8].includes(j)||A.includes(j)&&[0,8].includes(i))))throw Error("middle row labels");
const P=[3,5,6,9,10,12,17,18,20,24,33,34,36,40,48];let same=0,cross=0;
for(const t of P){
 const buckets=new Map(),check=t===3;for(const m of G[t]){
  const sig=lo.map(([,,w])=>par(m&w)).join("");
  const a=A.reduce((s,i,j)=>s|(par(m&C[i])<<j),0);
  const z=buckets.get(sig)??Array(16).fill(0);
  z[a]++;buckets.set(sig,z);
 }
 const entries=[...buckets].sort((a,b)=>a[1].reduce((s,x)=>s+x,0)-b[1].reduce((s,x)=>s+x,0));
 if(entries.length!==2||entries[0][0]!==entries[1][0].replace(/[01]/g,c=>1-c))throw Error("not complementary");
 const [u,v]=entries.map(e=>e[1]),two=[3,5,6,9,10,12];
 if(G[t].length===127){
   same++;if(G[t].some(m=>par(m&C[8]))||u[15]!==15||two.some(a=>u[a]!==1||v[a]<15)||v.reduce((s,x)=>s+x,0)!==106)throw Error("same shore");
   if(check&&!entries[1][0].includes("1"))throw Error("sharp witness");
 }else{
   cross++;if(G[t].length!==264||G[t].some(m=>!par(m&C[8]))||two.some(a=>u[a]<20||v[a]<20))throw Error("other shore");
 }
}
if(same!==6||cross!==9)throw Error("type counts");
```
