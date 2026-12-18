# Three cut repairs can be necessary for a shortest physical translation

The [physical translation theorem](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md) identifies the metric with shortest paths on Z/N whose generators are bit subsets with weighted cut cost. On the 8191-site clock, translation by **341** costs **44,892** and requires **three** generators along an optimal path. The three shifts 248, 8188 and 96 sum to 341 modulo 8191 and cost 17,640, 13,626 and 13,626. Any path with at most two cuts costs at least **44,964**, while the single-cut price is 53,664. This is an exact enumeration on the quotient of translations, not an enumeration of all rainbow orders.

For odd m = 5,7,9,11,13 the translation diameters are respectively 66, 396, 2184, 10938, 52578. Through m=11 every shift has an optimal expression with at most two cuts; at m=13 there are 130 requiring three. In increasing order of m the numbers where one cut is not optimal are 0,14,108,770,3770. This separation concerns the physical adjacent-repair metric, not the final direct replacement distance.

The replay first builds cut prices by adding the lowest bit of the subset. If the bit is i and the old subset is S, the cut weight changes by degree(i) minus twice the weight from i into S. Then use Dijkstra, keeping the minimum number of cuts among paths attaining minimum weight. All nonidentity generators have positive weight, so every arrival attaining optimum comes from a vertex of strictly smaller distance; tie-breaking in settling equal distances cannot affect the result. The two-cut value for the witness is also checked as an independent exhaustive min-convolution.

```js
function profile(m){
const n=(1<<m)-1,C=new Int32Array(n),W=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{let k=Math.abs(j-i);if(k&1)k=m-k;return (1<<k)-1;}));
const D=W[0].reduce((a,b)=>a+b);
for(let s=1;s<n;s++){const b=s&-s,i=31-Math.clz32(b),u=s^b;C[s]=C[u]+D;for(let t=u;t;t&=t-1) C[s]-=2*W[i][31-Math.clz32(t&-t)];}
const d=new Float64Array(n).fill(Infinity),h=new Int16Array(n),used=new Uint8Array(n),back=new Int32Array(n);d[0]=0;
for(let i=0;i<n;i++){let u=-1;for(let j=0;j<n;j++)if(!used[j]&&(u<0||d[j]<d[u]))u=j;used[u]=1;
 for(let s=1;s<n;s++){let v=u+s;if(v>=n)v-=n;let t=d[u]+C[s];if(t<d[v]||t===d[v]&&h[u]+1<h[v]){d[v]=t;h[v]=h[u]+1;back[v]=s;}}
}
let x=h.indexOf(Math.max(...h)), orig=x,P=[];while(x){let s=back[x];P.push(s);x=(x-s+n)%n;}
let two=C[orig];for(let i=1;i<n;i++)two=Math.min(two,C[i]+C[(orig-i+n)%n]);
return {m,diam:Math.max(...d),count:d.filter((x,i)=>x<C[i]).length,hist:[...h].reduce((z,t)=>(z[t]=(z[t]??0)+1,z),{}),orig,cost:d[orig],before:C[orig],two,P:P.map(s=>[s,C[s]])};
}
const want=[[5,66,0,0],[7,396,14,0],[9,2184,108,0],[11,10938,770,0],[13,52578,3770,130]];
for (const [m,d,count,c3] of want) {
 const z=profile(m);
 if(z.diam!==d||z.count!==count||(z.hist[3]??0)!==c3)throw Error(JSON.stringify(z));
 if(m===13&&(z.orig!==341||z.cost!==44892||z.two!==44964))throw Error("witness");
}
```

The 13-step case is the first among these checked sizes requiring three cuts. Whether the necessary number of cuts is unbounded remains open.
