# The complete one-apex gap census in linear time

The [complete width reduction and shorter-chart theorem](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) gives the exact candidate value
```
f_z(x,y)=N(x−y)−R(x)+R(y)−xy−J(x)−J(y)
             −z(ceil(x/2)+ceil(y/2)),  0≤x,y<N/2, z=0,1.
```
The endpoint gap asks for 3N/2 < f_z < 9N/4. The original compiler treats each y separately by binary search. Both shores are actually monotone in opposite directions: the whole lower boundary can be followed by one advancing pointer per z. This is a Ferrers staircase boundary on the **parameter board**, distinct from a staircase on the inversion tape itself.

## Opposite-shore inequality

The width theorem proves the x-increment is at least N/8. For the y-increment, when y is even, R(y+1)−R(y)=N/4 and J(y+1)−J(y)=ceil(y/4)≥0, so
```
f_z(x,y+1)−f_z(x,y) ≤ −N − x + N/4 ≤ −3N/4.
```
When y is odd, the reversal jump is negative. The same monotonicity of the earlier mirror register D(y)=ceil(y²/2)+2J(y) used in that theorem gives J(y+1)−J(y)≥−y/2>−N/4, since ceil((y+1)²/2)−ceil(y²/2)=y for odd y. The y-drop again exceeds 3N/4. The center term can only help. In particular at fixed x,z there is at most **one y** in the whole open gap.

For fixed z, increase y and keep t equal to the smallest x with f_z(t,y)>3N/2, or N/2 if none. The strict decrease in y makes t nondecreasing, so the search increments it at most N/2 times overall. At any row the old x-increment allows at most six candidates before reaching the far endpoint. Thus the output bitmap, including both central marks, is computed in **O(N)** time and **O(N)** memory. This uses the full width reduction, so it enumerates all one-apex tournaments in the gap, not only a chosen width.

## Census

| r | Interior odd counts | Attained | Missing | Parameter triples | Longest missing run |
|---:|---:|---:|---:|---:|---:|
| 20 | 786431 | 393514 | 392917 | 638912 | 17 |
| 21 | 1572863 | 786484 | 786379 | 1275363 | 17 |
| 22 | 3145727 | 1572019 | 1573708 | 2552139 | 21 |
| 23 | 6291455 | 3144353 | 3147102 | 5100698 | 23 |
| 24 | 12582911 | 6291755 | 6291156 | 10206632 | 22 |

At r=24, center states z=0,1 cover 3,943,460 and 3,944,566 values respectively. Their intersection is 1,596,271. The total remains near one half; the census does not establish a limiting coverage or rule out tournaments with two or more apex vertices. It gives an exact target list for a second-apex repair.

```js
function census(r){
const N=2**r,M=N/2,L=3*N/2,U=9*N/4;
let rev=new Int32Array(M),J=new Int32Array(M),seen=new Uint8Array(U-L-1);
for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2);}
let samples=0,pointers=0,project=[0,0];
for(let z=0;z<=1;z++){
 let t=0;
 for(let y=0;y<M;y++){
 const d=-N*y+rev[y]-J[y]-z*Math.ceil(y/2);
 const g=x=>(N-y)*x-rev[x]-J[x]-z*Math.ceil(x/2)+d;
 while(t<M&&g(t)<=L){t++;pointers++;}
 for(let x=t;x<M;x++){const v=g(x);if(v>=U)break;seen[v-L-1]|=1<<z;samples++;}
 }
}
let cnt=0,run=0,maxgap=0,both=0;for(let z of seen){if(z){cnt++;maxgap=Math.max(maxgap,run);run=0;}else run++;project[0]+=z&1;project[1]+=(z>>1)&1;if(z===3)both++;}
return [r,seen.length,cnt,samples,Math.max(maxgap,run),pointers,project,both];
}
const want=[[20,786431,393514,638912,17,1048576,[246950,246878],100314],[21,1572863,786484,1275363,17,2097152,[493391,492523],199430],[22,3145727,1572019,2552139,21,4194304,[985600,985841],399422],[23,6291455,3144353,5100698,23,8388608,[1971120,1971055],797822],[24,12582911,6291755,10206632,22,16777216,[3943460,3944566],1596271]];
for(const a of want)if(JSON.stringify(census(a[0]))!==JSON.stringify(a))throw Error("replay");
```
