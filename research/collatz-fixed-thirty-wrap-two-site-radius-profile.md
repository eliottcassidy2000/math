# Two sites determine the fixed-board distance at every square radius

On the [fixed 30-wrap board](https://github.com/eliottcassidy2000/math/blob/6c2d488e8862c695ba91582858b19ccd8da2c53e/research/collatz-thirty-wrap-absolute-distance-finite-capacity-441.md), let H_i(R) count distinct eligible products with bit i in their support and both coordinates at most R. Eligibility still means P<31M and coordinates less than the least order M. Then the greatest distance attainable at *any* radius R is exactly **min(H_7(R),H_9(R))**.

No mask touches both sites. At every radius, each other site has at least min(H_7,H_9) eligible products with its *singleton mask*. Thus any difference involving one of those sites is covered by its singleton bank. The only remaining differences are sites 7 and 9 and their union, which has the sum of their distances. The replay checks the singleton dominance after each batch of products at equal minimum radius and certifies the entire profile. Comparing the two d-th order statistics, site 7 sets the radius at d=1,7,9–44, site 9 at all other d≤441.

| Distance | Sharp radius | Minimum reads at that radius |
|---:|---:|---:|
| 1 | 9137 | 10 |
| 2 | 9309 | 20 |
| 3 | 10742 | 30 |
| 4 | 11143 | 40 |
| 5 | 11633 | 49 |
| 6 | 11633 | 59 |
| 7 | 11839 | 68 |
| 8 | 12592 | 76 |

For these eight rows all available nonsingleton masks are disjoint pairs, with at most d/2 products per pair. Take all the pair products and fill each incident site to degree d using singletons. Each pair then has distance d on either singleton input and at least d on the joint input, which reads 2(d−t) for t pair products. Conversely, sum the ten singleton demands: one pair product can save at most one read. The exact one-error radius therefore needs twice the number of reads of [the unconstrained one-error optimum](https://github.com/eliottcassidy2000/math/blob/2394ab2787888c2702496c396048a9c1676dd823/research/collatz-30-wrap-absolute-hybrid-code.md).

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const mask=P=>m.reduce((s,n,i)=>s|((((P%n)^(P%(n+12)))&1)<<i),0);
const P=new Set();
for(const n of m)for(let j=1;j<=30;j++)for(let x=j*n;x<j*(n+12)&&x<31*m[0];x++)P.add(x);
const A=[];
for(const x of P){
 let a=Math.floor(Math.sqrt(x)),lo=Math.ceil(x/(m[0]-1));while(a>=lo&&x%a)a--;
 if(a>=lo){const v=mask(x);if(!v||(v&640)===640)throw Error('mask');A.push([x/a,v]);}
}
if(A.length!==19257)throw Error('pool');
A.sort((a,b)=>a[0]-b[0]);
const C=Array(1024).fill(0),T=[[],[]],R=[],N=[];
for(let i=0,h=0;i<A.length;i++){
 const [r,v]=A[i];C[v]++;
 if(v&128)T[0].push(r);if(v&512)T[1].push(r);
 if(i+1<A.length&&A[i+1][0]===r)continue;
 const d=Math.min(T[0].length,T[1].length);
 for(let s=0;s<10;s++)if(s!==7&&s!==9&&C[1<<s]<d)throw Error('singleton');
 while(h<d){
  R[++h]=r;
  if(h<=8){
   let n=0,bits=0;
   for(let a=1;a<1024;a++)if(C[a]&&(a&(a-1))){
    const b=a&(a-1);
    if((b&(b-1))||bits&a||2*C[a]>h)throw Error('pairs');
    bits|=a;n+=C[a];
   }
   N[h]=10*h-n;
  }
 }
}
if(R.length!==442||R.slice(1,9).join()!=='9137,9309,10742,11143,11633,11633,11839,12592'||
 N.slice(1).join()!=='10,20,30,40,49,59,68,76')throw Error('profile');
for(let d=1;d<=441;d++){
 const x=T[0][d-1],y=T[1][d-1],left=d===1||d===7||(d>=9&&d<=44);
 if((left?x<=y:y<=x)||Math.max(x,y)!==R[d])throw Error('bottleneck');
}
```
