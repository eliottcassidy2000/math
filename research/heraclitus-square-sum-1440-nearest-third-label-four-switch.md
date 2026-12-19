# A third stitch label at 1440: four changes are necessary and 261 attain it

Start from any of [Weil's five two-label optimal paths at k=1440](https://github.com/eliottcassidy2000/math/blob/b92a47cb484eb9a840951dbc6c5aee54bb031a26/research/weil-square-sum-optimal-two-label-stitches-at-144-and-1440.md), keeping the two full retained slices, both endpoints, and Hamilton optimality (exactly 1,440 stitch edges in all). Count the edit size q as the number of old stitch edges removed, equivalently the number of new ones inserted. If the resulting path has a third stitch sum and at most three stitch sums, q is **at least four**. At q=4 there are exactly **261** paths among these neighborhoods: 136 from the (1089,3969) seed with free endpoint 1 and 125 from the same palette with endpoint 2881. The new sum is 3249=57² in every case. This is a nearest-neighbor statement around the five two-label paths, not a census of all three-label paths.

## Conserved endpoint sum

Compress to the physical ports using the [radius–chord stitch theorem](https://github.com/eliottcassidy2000/math/blob/127d15d8527ebc4d317b18f41f730945189694b5/research/literal-radius-chord-two-slice-square-sum-stitch-floor.md). The high port H=1,036,800 and one small port e remain unmatched by the stitch matching. All changes therefore take place on small ports 1,…,2881. The old and new matchings cover the same labeled multiset of changed vertices. Assume the two original labels s<t still occur; that is automatic for q≤4, as each color occurs at least 71 times in the five seeds. Let z be the novel square, let m be its multiplicity among new edges, and let j be the old number of t-edges removed minus the new number inserted. Endpoint conservation gives
```
m(z−s) = j(t−s),  1≤m≤q,  m−q≤j≤q.
```
For a given z, let g=gcd(|z−s|,t−s). Then the least possible m is m₀=(t−s)/g, with j₀=(z−s)/g, and every positive pair is an integer multiple of that one. Thus the arithmetic lower bound is q≥max(m₀,j₀,m₀−j₀). Checking squares 4≤z≤5761 gives these minima when both old labels are retained, before any geometric constraint:

| Old palette | Smallest arithmetic q | First new square | (m₀,j₀) |
| --- | ---: | ---: | --- |
| 144,3025 | 67 | 961 | (67,19) |
| 841,3721 | 5 | 121 | (4,−1) |
| 1089,3969 | 4 | 3249 | (4,3) |

Hence a four-change operation removes one 1089 edge and three 3969 edges and inserts four 3249 edges. This gives a short exact reason that no 2- or 3-switch can yield a third color. The larger arithmetic minima in the table are not claims of realizability.

## Every candidate four-switch is an eight-cycle

Let B be the old stitch involution on the matched small ports. Every new edge is on the reflection C(x)=3249−x. On the changed ports B∪C is 2-regular, and each alternating cycle in it separately conserves the endpoint sum. The reduced multiplicity m₀=4 rules out any shorter nonempty switch cycle. Thus the four new edges lie in one eight-cycle containing exactly one old 1089 edge. Let l be the smaller endpoint of that edge. Alternating old and new gives, in order,
```
l, 1089−l, 2160+l, 1809−l, 1440+l, 2529−l, 720+l, 3249−l, l.
```
Both directions use the displayed reflections exactly. For e=1, the admissible l are 368,…,544; for e=2881 they are 369,…,544. The lower bounds just enforce that the final large endpoint 3249−l is in the matched interval; the upper bound comes from l<1089−l. All other positions satisfy their indicated old and new domains on those intervals. These cycles are distinct, with just one low edge each.

Replace the four old stitch edges in that cycle by the C edges, then traverse the union with the retained matching A from H. The exact counts are 136/177 for e=1 and 125/176 for e=2881. The remaining candidates close one or more unwanted components. Different cycles produce distinct edge sets, and the two endpoint classes cannot coincide. This exhausts the four-change level among all five two-label seeds.

Two representative full-board replays were also run on [1,2,073,599], not just the port quotient:
- e=1, l=368: counts 542, 4, 894 at sums 1089, 3249, 3969;
- e=2881, l=369: counts 543, 4, 893 at the same sums.
Both retain 1,036,799 edges of sum 2,073,600 and 1,035,359 of sum 2,076,481, and visit every vertex once. The [144-board census](https://github.com/eliottcassidy2000/math/blob/b92a47cb484eb9a840951dbc6c5aee54bb031a26/research/weil-square-sum-optimal-two-label-stitches-at-144-and-1440.md) has different endpoint types, so this fixed-endpoint nearest-color result is specific to 1440.

## Exact port replay
```js
const k=1440,h=2*k+1,a=k*k,H=a/2;
function rem(x,p){return ((x%p)+p)%p;}
function gcd(x,y){for(x=Math.abs(x);y;)[x,y]=[y,x%y];return x;}
for(const [s,t,Q] of [[144,3025,67],[841,3721,5],[1089,3969,4]]){
 let q=Infinity;
 for(let j=2;j*j<=2*h-1;j++){
  const z=j*j;if(z===s||z===t)continue;
  const g=gcd(z-s,t-s),m=(t-s)/g,j0=(z-s)/g;
  q=Math.min(q,Math.max(m,j0,m-j0));
 }
 if(q!==Q)throw Error("arithmetic floor");
}
const fix=rem(a*((h+1)/2)-1,h)+1;
function A(x){if(x===H)return fix;const y=rem(a-x-1,h)+1;return y===x?H:y;}
for(const [e,begin,expected] of [[1,368,136],[h,369,125]]){
 const B=new Int32Array(h+1);
 for(let x=1;x<=h;x++)if(x!==e){
  const v=[1089-x,3969-x].filter(y=>1<=y&&y<=h&&y!==e&&y!==x);
  if(v.length!==1)throw Error("old stitch");
  B[x]=v[0];
 }
 let count=0;
 for(let l=begin;l<=544;l++){
  const C=[l,1089-l,2160+l,1809-l,1440+l,2529-l,720+l,3249-l];
  for(let i=0;i<8;i++)if(i%2? C[i]+C[(i+1)%8]!==3249 : B[C[i]]!==C[i+1])throw Error("cycle");
  const M=new Set(C);let x=H,n=1;
  while(n<=h){
   const y=A(x);n++;x=M.has(y)?3249-y:B[y];if(!x)break;
   n++;
  }
  if(n===h+1&&!x)count++;
 }
 if(count!==expected)throw Error("count");
 console.log({e,count});
}
```
