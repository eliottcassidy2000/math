# Fourteen cubic sites suffice for the full irrational open interval

2026-12-22. The [36-site guarded construction](https://github.com/eliottcassidy2000/math/blob/0095c06759e980c80a803453e868f89dafdc3a85/research/weil-planar-cubic-irrational-crossover-guarded-regrouping-open-interval.md) is not close to optimal. A direct search in a finite two-mass carrier finds **one 14-site history realizing every 1<U/V<2**, including all irrational ratios in that interval. Our exact ten-site real-weight rigidity excludes any budget <=10. Thus the first open ratio interval occurs at 12 or 14 sites, not 36. We have not excluded arbitrary real-weight histories with 12 sites.

Put R=r=U−V, S=s=2V−U, so U=2R+S, V=R+S with R,S>0. A strand is (a,b,m) meaning weight aR+bS and nonempty three-state mask m. Restrict the search to a,b nonnegative integers, not both zero. Both mass totals in each of the three states are independently conserved, so this carrier is finite and has bounded word length. Complete reversible neighbors duplicate a mask while partitioning its mass vector, or partition a mask into disjoint nonempty pieces with identical mass vectors; the inverse merges. Using bidirectional BFS, unique sphere sizes on both ends through radius 7 are 1,10,75,358,1302,3591,7907,14791. Intersection first occurs at distance 14. This is sharp WITHIN the nonnegative integer coefficient carrier; arbitrary real-weight configurations are not reduced to it.

Explicit shortest history, in colon notation a:b:m:
```
2:1:5,1:1:6
2:1:4,2:1:1,1:1:6
2:1:4,1:0:1,1:1:1,1:1:6
2:1:4,1:0:1,1:1:7
2:1:4,1:0:1,1:1:2,1:1:5
2:1:4,1:0:1,1:0:2,0:1:2,1:1:5
2:1:4,1:0:1,1:0:2,0:1:2,0:1:5,1:0:5
2:1:4,1:0:1,1:0:2,0:1:7,1:0:5
1:1:4,1:0:4,1:0:1,1:0:2,0:1:7,1:0:5
1:1:4,1:0:5,1:0:2,0:1:7,1:0:5
1:1:4,1:0:7,0:1:7,1:0:5
1:1:4,1:1:7,1:0:5
1:1:4,1:1:2,1:1:5,1:0:5
1:1:4,1:1:2,2:1:5
1:1:6,2:1:5
```

At every step one adjacent strand splits into two or two adjacent strands merge; their three-state mass totals agree as exact pairs. All lane forms are nonnegative nonzero, so this same history works all across the open interval. The planar-strip drawing and unequal-boundary identity proof are as before. Fourteen sites are counted before degree-two subdivision.

Exact replay for the finite carrier:

```js
const enc=a=>a.map(v=>v.join(":")).join(","),dec=s=>s.split(",").map(v=>v.split(":").map(Number));
const start=enc([[2,1,5],[1,1,6]]),end=enc([[1,1,6],[2,1,5]]);
function expand(s){let a=dec(s),out=[];const add=(i,j,b)=>out.push(enc([...a.slice(0,i),...b,...a.slice(i+j)]));
 for(let i=0;i<a.length;i++){
 let [r,t,m]=a[i];
 for(let x=0;x<=r;x++)for(let y=0;y<=t;y++)if((x||y)&&(x!==r||y!==t))add(i,1,[[x,y,m],[r-x,t-y,m]]);
 for(let b=(m-1)&m;b;b=(b-1)&m)add(i,1,[[r,t,b],[r,t,m^b]]);
 if(i+1<a.length){let [u,v,n]=a[i+1];if(m===n)add(i,2,[[r+u,t+v,m]]);if(!(m&n)&&r===u&&t===v)add(i,2,[[r,t,m|n]])}}
 return out}
function ball(root,d){let q=new Set([root]),a=new Map([[root,0]]),sizes=[1];for(let j=1;j<=d;j++){
 let nq=new Set();for(let s of q)for(let v of expand(s))if(!a.has(v))nq.add(v);
 for(let v of nq)a.set(v,j);q=nq;sizes.push(q.size)}return [a,sizes]}
let [a,sa]=ball(start,7),[b,sb]=ball(end,7);
if(sa.join()!=="1,10,75,358,1302,3591,7907,14791"||sa.join()!==sb.join())throw Error("shells");
let min=Infinity;for(let [v,d]of a)if(b.has(v))min=Math.min(min,d+b.get(v));
if(min!==14)throw Error("distance");
```

Three fresh archive splices:
- [Mixed Frobenius frame shortest word](https://github.com/eliottcassidy2000/math/commit/8ff497e928f6e737fced786d86d9ec92c9b3326e) finds the shortest word by retaining an entire joint row state. Here the two independent masses plus three witness bits are the joint register.
- [Shortest dyadic extinction words](https://github.com/eliottcassidy2000/math/commit/a04dc98802be8a8187c0ed90b7fae1e473e322a5) separates a symbolic recursive word from its integer lift; here the symbolic path lifts to every positive assignment of two masses.
- [All-order fixed-Q shortest-word compiler](https://github.com/eliottcassidy2000/math/commit/aedfb657f6bfaa1affa396e58929afa8bda3129b) keeps a finite quotient bank distinct from the unbounded height; here the finite coefficient carrier computes a uniform open ratio family rather than one particular rational.
