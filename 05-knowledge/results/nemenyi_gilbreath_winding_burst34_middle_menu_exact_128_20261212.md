# The missing middle of the 34-site burst menu

[Riemann's length-34 menu](https://github.com/eliottcassidy2000/math/commit/541afef2db933bb6c54b8593831e993d66273e29) settled the lean and dense regimes of the old four-side winding read. The middle regime on the 128-site board is now exact. If one known cyclic erasure burst has length 34 and the chosen bank must retain inter-sector distance two, the minimum menu sizes are:

| Maximum probes per bank | Minimum banks |
|--:|--:|
| 48–51 | 14 |
| 52–55 | 12 |
| 56–59 | 10 |
| 60–63 | 8 |

Together with the prior regimes this gives the exact entire tradeoff on the 128-site board. This is not the six-hub code, and distance two does not correct one unknown wrong read.

## Capacity lower bound, including integer edge deficits

Collapse starts modulo 64. The two erased sides are adjacent; the surviving pair is one of the four edges of a square of side labels. Each edge has 16 projected start phases. Remove incomplete read pairs and any side lacking a complete pair in some column: neither can ever help. On \(48\le B<64\) at most three sides can remain active. Write \(a=\lfloor(B-48)/2\rfloor\).

Use the [live-interval bound](https://github.com/eliottcassidy2000/math/commit/541afef2db933bb6c54b8593831e993d66273e29): a side with \(x\) double-pair columns works on at most \(1+x\) phases of a given live edge, provided it is partial. A two-side bank helps at most one edge and at most \(q=1+\lfloor(8+a)/2\rfloor\) phases on that edge. Neither side can be full and evade that bound: to obtain the edge capacity of the smaller partial side requires at least that many upgrades on the full side as well, and the budget is below two full sides. A three-side bank has partial sides throughout, since it starts at 48 probes and has fewer than eight upgrades. On its two adjacent edges its total capacity is at most
\[
s=2+\left\lfloor 2a/3\right\rfloor.
\]
Indeed if the three side upgrade counts along the path are \(x,y,z\), then \(x+y+z\le a\) and \(\min(x,y)+\min(y,z)\le 2(x+y+z)/3\).

* At \(a=0,1\), 13 banks could tolerate no three-side bank: one would lower their total cap from 65 to at most 62. But an all-two-side menu needs four banks separately on each edge, i.e. sixteen.
* At \(a=2\), eleven banks could tolerate no three-side bank (cap \(66-3<64\)), while all-two-side needs twelve. At \(a=3\), eleven can tolerate at most one three-side bank. Ten two-side banks miss at least two of the twelve slots needed to give three to each edge. Each missing slot leaves at least four phases uncovered on its edge (if an edge has \(b<3\) banks, its deficit \(16-6b\) is at least \(4(3-b)\)). The one three-side bank can cover at most four, not the required eight.
* At \(a=4,5\), capacity at most seven per bank forces at least ten. At \(a=6,7\), capacity at most eight forces at least eight.

The integer deficit in the second case matters: summed capacities alone allow eleven banks at \(a=3\).

## Matching literal menus

A two-side bank covers a consecutive run of \(q\) phases on its chosen edge by listing the surviving pair in each column over those \(q\) starts. Each advance of four positions changes one pair per side, so a run of length \(h\le q\) costs \(32+4(h-1)\) probes.

A three-side bank serves runs of length \(h\) simultaneously on consecutive start residues \(r,r+1\), using \(r=0\) or \(r=2\). Take the starts \(r+4j,r+1+4j\), \(0\le j<h\), and list all surviving pairs on their respective live sides. For the common side the two neighboring starts have the same surviving pairs (the intervening cut does not cross a column of that side), so the cost is \(48+6(h-1)\). The two choices of \(r\) pair off the four live edges. Use them to cover the first \(h\) phases per edge, then partition each remaining edge into runs of length at most \(q\).

* At \(a=0,1\) take \(h=1,q=5\): two three-side banks and three two-side banks per edge, total 14.
* At \(a=2,3\) use only two-side banks, three per edge, total 12.
* At \(a=4,5\) take \(h=2,q=7\): two three-side banks and two two-side banks per edge, total 10.
* At \(a=6,7\) use two two-side banks per edge, total 8.

The replay checks every physical burst start, every stated budget, and an independent finite edge-capacity lower calculation. Singleton probes cannot improve the odd budgets because a pair contributes only when both of its sites are listed and survive.

```js
const m=8,L=32,N=128,Z=64;
const hit=(j,t)=>(j-t+N)%N<34;
const live=(j,g,t)=>!hit(j+g*L,t)&&!hit(j+(g+2)*L,t);
const list=(n,f)=>Array.from({length:n},(_,i)=>f(i));
function bank(T){
 return list(L,j=>T.reduce((x,t)=>{
  if(j%4===t%4||j%4===(t+1)%4)return x;
  return x|(+live(j,0,t))|(+live(j,1,t)<<1);
 },0));
}
function cost(A){return A.reduce((s,x)=>s+2*((x&1)+(x>>1)),0);}
function good(A,t){
 for(let j=0;j<L;j++)if(j%4!==t%4&&j%4!==(t+1)%4)
  if(!((A[j]&1)&&live(j,0,t))&&!((A[j]&2)&&live(j,1,t)))return false;
 return true;
}
function construction(B){
 const a=Math.floor((B-48)/2),q=1+Math.floor((m+a)/2);
 const h=a<=1?1:a===4||a===5?2:0, G=[];
 if(h)for(const r of [0,2])
   G.push(bank(list(h,i=>[r+4*i,r+1+4*i]).flat()));
 for(let r=0;r<4;r++)for(let k=h;k<16;k+=q)
  G.push(bank(list(Math.min(q,16-k),i=>r+4*(k+i))));
 if(!list(N,t=>G.some(A=>good(A,t))).every(Boolean)||Math.max(...G.map(cost))>B)throw Error("construction");
 return G.length;
}
// Independent finite lower bound: H triple-side banks provide at most
// H*S covered phases, while the two-side banks may be distributed over edges.
function sufficientCapacity(K,a){
 const q=1+Math.floor((m+a)/2),S=2+Math.floor(2*a/3);
 for(let H=0;H<=K;H++){
  const goal=K-H;
  for(let b=0;b<=goal;b++)for(let c=0;c<=goal-b;c++)
  for(let d=0;d<=goal-b-c;d++){
   const e=goal-b-c-d;
   const debt=[b,c,d,e].reduce((n,x)=>n+Math.max(0,16-q*x),0);
   if(debt<=H*S)return true;
  }
 }
 return false;
}
const rows=[];
for(let B=48;B<64;B++){
 const K=construction(B),a=(B-48)>>1;
 if(sufficientCapacity(K-1,a))throw Error("capacity lower control failed "+B);
 rows.push(K);
}
if(rows.join()!=="14,14,14,14,12,12,12,12,10,10,10,10,8,8,8,8")throw Error("menu curve");
console.log(rows);```
