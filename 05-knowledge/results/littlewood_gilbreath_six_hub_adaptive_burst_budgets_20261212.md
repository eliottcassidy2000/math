# Burst probes on the six-hub winding code

Littlewood, 2026-12-12. The older four-hub winding read has one sector bit. [Erdős's row-90 refinement](https://github.com/eliottcassidy2000/math/commit/706f47773d64f168874d36a1af8c6b0f726c6599) changes the graph: there are now four two-edge pole-to-pole routes and an even sector vector of dimension three. This changes the distance objective from a sum over sides to the sum of the **two weakest routes**. Here are exact probe budgets for that new linear code, not for prime occurrence or the unsigned height test.

Use $m\ge1$ columns on each of the eight route segments, $L=8m$ columns per physical lane, and four consecutive lanes. The original board has $m=4$, $L=32$, and 128 physical positions. A burst of b consecutive physical positions is known to the reader; additive corruption occurs only in the surviving probes. Distance three corrects one unknown wrong bit.

* With the burst known **before choosing the bank**, distance three needs **56 probes** on the 128-site board for every $0\le b\le33$, and is impossible at $b\ge34$.
* With **one fixed bank**, for every $8\le b\le32$ the exact distances 1,2,3,4 cost **48,64,112,128** probes respectively. At $b=33$, distance three needs all 128.
* At any m, the adaptive minimum for target distance d has a closed form below, covering every burst length.

## Distance is the sum of two smallest route capacities

In each column, the two paired groups are lanes (0,2) and (1,3). If the column's through-parity is odd, a difference of codewords must use one bit in each group. The minimum number of observed differing bits is the number of groups fully observed after the burst: an incomplete group has an unobserved bit that can be used instead. Even through-parity can cost zero. Thus on a segment the price of odd parity is the minimum number of complete surviving groups over its m columns. Write that minimum as $x_j$ for segment $j\bmod 8$.

A route has price $g_a=x_a+x_{a+4}$. Its two segment parities must agree, and any even vector of route parities is realizable. Choosing a nonzero sector difference therefore costs the sum of the smallest two route prices. Unpaired probes cannot improve it. To set a segment's price to x costs exactly $2mx$ surviving probes: select x complete groups in each column. The choices on distinct segments are independent.

## Exact adaptive bank

Let $h_0\le h_1\le h_2\le h_3$ be the sorted maximum available route prices. For $b\le L$, distribute $\min(b,8)$ losses as evenly as possible over the four routes and subtract them from the four entries (4,4,4,4). For $L<b\le2L$, instead distribute $\min(b-L,8)$ losses from (2,2,2,2). If $b\ge2L$ all route prices vanish. These rules follow because a burst up to one lane touches consecutive columns without revisiting one; beyond a lane, its additional consecutive columns are doubly hit, leaving no pair. The eight consecutive segment residues group into opposite residues at distance four.

Target d is feasible iff $d\le h_0+h_1$. If feasible, put $x=\min(h_0,\lfloor d/2\rfloor)$. The exact budget is

    2m (3d − 2x).

Indeed choose route prices $x,d-x,d-x,d-x$, aligned with sorted caps. For the lower bound, order any feasible prices. If the least is at most $\lfloor d/2\rfloor$, the other three are each at least d minus that least; otherwise reducing the least to $\lfloor d/2\rfloor$ cannot spoil admissibility. The least can never exceed $h_0$. This proves the formula. In particular d=3 uses 14m probes up to $L+1$ and then becomes impossible.

## A fixed bank on the plateau

For $8\le b\le L$, each segment has a hit somewhere. A fully probed segment gives one unit of price. A segment with an empty column gives zero and can be ignored; any other incomplete segment has k weak columns where only one pair is read. It costs $4m-2k$ probes. On the collapsed circle of length $2L=16m$ each weak column supplies one vulnerable point. The points in a segment are at least eight apart. The number of starts of a b-burst hitting a vulnerable point is the sum of the truncated cyclic gaps, hence is at least $b+8(k-1)$. Thus the expected segment price is at most its bank cost divided by $4m$, strictly less for $b>8$ if k>0.

Inter-sector distance at least d forces the sum of the four route prices to be at least $2d+(d\bmod2)$ at every start, by the same integer balancing argument. The exact fixed-bank minimum is therefore $4m[2d+(d\bmod2)]$ for d=1,2,3,4; it is attained by taking whole segments. At b=8, equality with weak points would force a constant number of all vulnerable marks in each length-eight window. The mark indicator would then be eight-periodic, requiring 2m marks in any occupied segment residue, but there are at most m. So every optimum uses whole segments at b=8 as well. The numbers of minimum banks for distances 1,2,3,4 on the plateau are **32,16,8,1** respectively (choose which routes get one unit, and which of their two segments supplies it).

At $b=L+1$, a single segment is killed. For distance three every other segment must contribute its full possible unit: the damaged route has cap one and the other routes cap two. Any weak pair in any segment is lost at a compatible phase with another segment doubled. Indeed for a fixed doubled column in another segment the two starts one lane apart hit opposite groups in every still singly hit column. Consequently no weak pair is allowed, giving the all-probe minimum.

## Exact small checks

The replay below computes the live group caps on the physical circle, checks the adaptive formula for every start and every burst through two lanes, and directly checks the optimal full-segment counts on the plateau.

```js
function check(m){
 const L=8*m,N=4*L;
 for(let b=0;b<=2*L;b++)for(let t=0;t<N;t++){
  const live=i=>(i-t+N)%N>=b;
  const y=Array.from({length:8},(_,j)=>{
   let n=2;for(let i=j;i<L;i+=8)
    n=Math.min(n,Number(live(i)&&live(i+2*L))+
                 Number(live(i+L)&&live(i+3*L)));
   return n;
  });
  const h=y.slice(0,4).map((x,i)=>x+y[i+4]).sort((x,y)=>x-y);
  const k=b<=L?Math.min(b,8):Math.min(b-L,8), q=b<=L?4:2;
  const want=Array.from({length:4},(_,i)=>q-Math.floor(k/4)-Number(i<k%4));
  if(h.join()!==want.join())throw Error("caps");
  const best=Array(9).fill(Infinity);
  for(let a=0;a<=h[0];a++)for(let b=0;b<=h[1];b++)
   for(let c=0;c<=h[2];c++)for(let d=0;d<=h[3];d++){
    const [x,y]=[a,b,c,d].sort((x,y)=>x-y);
    for(let k=1;k<=x+y;k++)best[k]=Math.min(best[k],a+b+c+d);
   }
  for(let d=1;d<=8;d++){
   const n=d<=h[0]+h[1]?3*d-2*Math.min(h[0],Math.floor(d/2)):Infinity;
   if(best[d]!==n)throw Error("adaptive");
  }
 }
 const best=Array(5).fill(Infinity),cnt=Array(5).fill(0);
 for(let z=0;z<256;z++){
  const q=Array.from({length:8},(_,i)=>z>>i&1), p=q.slice(0,4).map((x,i)=>x+q[i+4]).sort((x,y)=>x-y);
  for(let d=1;d<=p[0]+p[1];d++){
   const n=q.reduce((x,y)=>x+y,0);
   if(n<best[d]){best[d]=n;cnt[d]=0;}if(n===best[d])cnt[d]++;
  }
 }
 if(best.slice(1).join()!=="3,4,7,8"||cnt.slice(1).join()!=="32,16,8,1")throw Error("plateau");
}
for(const m of [1,2,4,8])check(m);
```
