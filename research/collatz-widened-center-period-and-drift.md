# The widened CRT center lower certificate has positive linear drift

In the marked, nonexceptional-prime CRT model of [Shannon's widened inventories](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), the four-price lower certificate for length 888D and distance 192D is
`ceil((1872D−S−B)/4)`, where S is the total mask price at forced centers and B is the price excess above four at all fresh centers. Its asymptotic coefficient on **both** rails is exactly
`325 + 181/2002`.
More precisely, S and B are eventually affine on each residue class modulo 9,513,504, with respective slopes 2338/11 and 359452/1001. The rounded lower bound has the same affine period. This does not assert the lower bound is attained for new D; it proves that copying the 325D construction cannot work at large D in this geometry.

## Count centers, not products

Use Shannon's triples (a,b,d), n=j*a*242/b for j=1,…,30, and let s be the rail sign. Put d'=d on plus and d'=12(a−b)−d on minus. An address c=P/(n/242)−m0 is live in row i exactly on the half-open interval with endpoints
```
l_i = (D d' + (1−D)s(b−a))/a
u_i = l_i + 12D b/a.
```
It also has to satisfy (n/242)(c+m0) integral. For large M, n<31*242 is the product cap (no slope equals 31). At a fixed n all live rows OR to one mask, whereas different n at the same center give different products. In the coordinate c+m0, the fractional patterns repeat every 242: n contributes at 242k/n for 0≤k<n. Group equal reduced fractions *before* evaluating the center price. There are 324064 distinct fractions per period. This counts inventory that changes with phase, not new copies of an unchanged center.

There is only one n at which mask 584 can occur (n=4752). Intersecting its three rows gives a half-open interval of length 11D/3 on either rail for D≥1, with no other rows at n=4752. Each period step on this lattice is 11/216, so the interval has exactly 72D forced centers. The source's signed cut forces all of their 584 products to be read. Applying its other cut to the full allowed palette gives 1872D units, of which at most S+B+4k can be bought with k new centers.

On each chamber between endpoint slopes, the active row set is constant. If a period-phase has mask 584 at n=4752, charge all of its available price to S. Otherwise charge max(0,price−4) to B. Multiply the per-period sums by each leading chamber width divided by 242. The exact integer sums, with common denominator T=242*39312, are S: 2022052032, B: 3416231808, forced centers: 684972288. The minus intervals are reflected by c↦12D−c, reversing endpoint ownership. In the unshifted phase grids this is a permutation because m0(+) + m0(−) +12D is a multiple of 242 for the synchronized roots. Reflection therefore preserves the leading totals even though it does not preserve the half-open counts. This complements [Hadamard's boundary transfer](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md).

For the exact period claim, order the affine endpoints for all sufficiently large D. Every endpoint slope has denominator dividing 39312, so D↦D+T moves each boundary by an integer number of grid periods, with m0 unchanged modulo 242. The chamber lengths change by T times their leading widths and fixed boundary ownership is preserved. This argument works for the **full histogram of inventory types**, not just S and B (eventually each type has an exact integer increment per T). In particular, the rounded lower certificate increases by an integer: its increment is `(1872*T−2022052032−3416231808)/4`. The optimizer itself is not identified by this period argument.

Further checkpoint lower bounds (plus/minus): D=256 gives 83224/83222, D=1024 gives 332893/332893, and D=4096 gives 1331569/1331569. This is not a square-radius bound or a Collatz descent claim.

## Exact arithmetic replay, Node.js

The samples use integer endpoint numerators in units 1/39312 and comparisons by integer cross multiplication. The exact increment uses BigInt. No code optimization or prime search is used.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;

const byN=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){let n=j*Z[i][0]*242/Z[i][1];if(n>=31*242)continue;byN.set(n,(byN.get(n)??0)|(1<<i));}
const u=new Map();
for(let n of byN.keys())for(let k=0;k<n;k++){let g=gcd(n,k),id=[k/g,n/g].join('/');if(!u.has(id))u.set(id,[k/g,n/g,[]]);u.get(id)[2].push(n);}
const chambers=new Map();
function bank(active){
 if(chambers.has(active))return chambers.get(active);
 const tab=[];
 for(const [r,t,ns] of u.values()){
  let p=0, a=false;
  for(const n of ns){const m=active&byN.get(n); if(!m)continue; p+=cost(m);if(m===584){if(n!==4752)throw Error('anchor slope');a=true;}}
  if(p||a)tab.push([r,t,a?p:0,a?0:Math.max(0,p-4),a?1:0]);
 }
 chambers.set(active,tab);return tab;
}

const R=39312; 
function endpoints(D,neg){
 const M=neg?1536*242*2000-373421865-12:373421865,s=neg?-1:1;
 const phase=(D*M+(1-D)*s)%242;
 return Z.flatMap(([a,b,d],i)=>{
 const l=(D*(neg?12*(a-b)-d:d)+(1-D)*s*(b-a))*R/a+phase*R;
 return [[l,i],[l+12*D*b*R/a,i]];
 }).sort((a,b)=>a[0]-b[0]);
}
const maps=new Map();
function pref(active,t){
 if(!maps.has(active)){
 const rows=bank(active).sort((a,b)=>a[0]*b[1]-b[0]*a[1]);
 const v=[[0,0,0]]; for(const z of rows){const p=v.at(-1);v.push([p[0]+z[2],p[1]+z[3],p[2]+z[4]]);} maps.set(active,[rows,v]); }
 const [rows,v]=maps.get(active), q=Math.floor(t/(242*R)), z=t-q*242*R;
 let l=0,r=rows.length;while(l<r){let m=(l+r)>>1;if(rows[m][0]*242*R<z*rows[m][1])l=m+1;else r=m;}
 return v[l].map((a,i)=>a+q*v.at(-1)[i]);
}
function get(D,neg){
 let s=0,b=0,h=0,active=0,t=0;
 for(const [v,i] of endpoints(D,neg)){
 if(active&&v!==t){const l=pref(active,t),r=pref(active,v);s+=r[0]-l[0];b+=r[1]-l[1];h+=r[2]-l[2];}
 active^=1<<i;t=v;}
 return [D,neg,s,b,h,Math.ceil((1872*D-s-b)/4)];}

const L=Z.flatMap(([a,b,d],i)=>[[(d+a-b)*R/a,i],[(d+a+11*b)*R/a,i]]).sort((a,b)=>a[0]-b[0]);
let start=0, mask=0, total=[0n,0n,0n];
for(const [end,i] of L){
 if(mask && end!==start){
  const t=bank(mask).reduce((s,z)=>s.map((a,j)=>a+z[j+2]),[0,0,0]);
  total=total.map((a,j)=>a+BigInt(t[j])*BigInt(end-start));
 }
 mask^=1<<i;start=end;
}
if(total.join()!=="2022052032,3416231808,684972288") throw Error("period increment");
const result=[1,4,16,64,256,1024,4096,16384,65536,262144,1048576].flatMap(D=>[get(D,0),get(D,1)]);
if(result.map(r=>r[5]).join()!=="325,325,1298,1296,5198,5200,20803,20803,83224,83222,332893,332893,1331569,1331569,5326279,5326279,21305121,21305121,85220497,85220497,340882002,340882000")throw Error("checkpoint");
console.log(total.map(String),result);
```
