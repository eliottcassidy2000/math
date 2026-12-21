# Petersen's physical hidden-coordinate bank: two lies and the full fixed spectrum

[Littlewood's one-lie theorem](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) identifies the physical queries for [the five-cube slab atlas](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md): every query asks membership in a two-name subset of six known coordinates; there are exactly three distinct physical copies per pair. A global reversal complements every reply. This note concerns the marked coordinate gauge, not recovery of the triangle register or a Moore-57 existence result.

For **two wrong reads**, the exact fixed/adaptive budgets are **11/9** for the name only and **13/10** for name plus global sign.

## Exact adaptive lower bounds and replay

Let V(q,e)=Σ_(0≤i≤e) binom(q,i). A genuine label has that many possible length-q transcripts including all lie placements. With q=8, the total unsigned bound 6V(8,2)≤2^8 does not rule it out. But the first query necessarily splits 2 versus 4. On the branch matching four labels, 4 keep both lies and 2 keep one. With seven reads left the required volume is 4V(7,2)+2V(7,1)=132>128. This is a physical-query obstruction, not only a whole-tree information bound. For the joint sign/name case q=9 fails by total volume: 12V(9,2)=552>512.

For the upper bounds, the recurrence below searches in three disjoint banks indexed by lies already spent. It then replays every label against all error schedules of size at most two, including schedules falling after an early stop: 276 unsigned and 672 signed. Every terminal answer is exact and no pair uses more than its three physical copies. This is the same kind of mark separation as the [Gilbreath no-reread gate census](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md), but with different available queries.

```js
const adaptive = (signed,q,E=2)=>{const n=signed?12:6,all=(1<<n)-1;let es=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let x=(1<<i)|(1<<j);es.push(signed?x|((63^x)<<6):x);}const pc=x=>{let n=0;while(x){x&=x-1;n++}return n;};const vol=(q,e)=>{let v=1,c=1;for(let i=1;i<=Math.min(q,e);i++){c=c*(q+1-i)/i;v+=c;}return v};const wei=(a,k)=>a.reduce((s,x,i)=>s+pc(x)*vol(k,E-i),0);
const next=(a,m)=>a.map((v,i)=>(v&m)|(i===0?0:a[i-1]&(all^m)));const memo=new Set();let tried=0;
function go(a,k,c){let x=a.reduce((s,z)=>s|z,0);if(pc(x)<=1)return x;
if(!k||wei(a,k)>2**k)return null;
const id=[...a,k,c].join(",");if(memo.has(id))return null;tried++;
let z=[];for(let i=0;i<15;i++)if(((c>>(2*i))&3)<3){let no=next(a,all^es[i]),yes=next(a,es[i]);let u=wei(no,k-1),v=wei(yes,k-1);if(Math.max(u,v)<=2**(k-1))z.push([Math.max(u,v),i,no,yes,u,v]);}
z.sort((x,y)=>x[0]-y[0]);for(const [,i,no,yes,u,v] of z){let c1=c+(1<<(2*i));let L,R;if(u>=v){L=go(no,k-1,c1);if(L===null)continue;R=go(yes,k-1,c1);if(R===null)continue;}else{R=go(yes,k-1,c1);if(R===null)continue;L=go(no,k-1,c1);if(L===null)continue;}return [i,L,R];}memo.add(id);return null;}
const tree=go([all,...Array(E).fill(0)],q,0);if(tree===null)return {tried,ok:false};let checked=0;for(let v=0;v<n;v++)for(let w=0;w<2**q;w++)if(pc(w)<=E){let a=tree,d=0,c=Array(15).fill(0);while(Array.isArray(a)){let i=a[0];if(++c[i]>3)throw Error('repeat');a=a[1+(((es[i]>>v)&1)^((w>>d)&1))];d++;}if(a!==(1<<v)||d>q)throw Error('decode');checked++;}
return {ok:true,tried,checked,tree};};
for(const [sign,q,want] of [[false,8,false],[false,9,true],[true,10,true]]) {
  const a=adaptive(sign,q);
  if(a.ok!==want || (want && a.checked!==(sign?672:276))) throw Error('adaptive');
}
```

## Every fixed budget

A bank of m reads is a six-vertex multigraph of multiplicities w_ij≤3 and degrees d_i. The ordinary pair distance is d_i+d_j−2w_ij. Put D=2e+1. Require that distance ≥D, and for the signed bank additionally require it ≤m−D and m≥D (a name and its own reversal are at distance m). Enumerate nondecreasing degree sequences of total 2m; this is without loss under coordinate relabeling. For each pair the distance conditions give a closed integer interval for w_ij. Subtract the lower endpoints from the degree demands and solve the bounded residual degree equations by exhaustive recursion. Thus the replay enumerates every feasible fixed design, not just simple graphs or balanced degrees.

```
lies e:       0  1  2  3  4  5  6  7  8  9  10 11
name only:    4  7 11 14 19 22 26 29 34 37  41 44
name + sign:  5  9 13 15 21 25 29 33 38 43  45  --
```
No fixed bank survives more than 11 unsigned or 10 signed lies: for the full physical bank m=45 and every ordinary pair distance is 24, with complementary distance 21. Dropping reads cannot improve the minimum distance. Simple witnesses for the two-lie line are an 11-edge graph with four degrees 4 and two degrees 3 (the degree-3 vertices connect to different three-subsets of the four others, with K4 minus the edge between the two doubly touched vertices on those four), and K6 minus two disjoint edges for the 13-read signed case.

```js
const feasible = (M,D,signed)=>{let n=6;const g=(d)=>{const lo=Array.from({length:n},()=>Array(n).fill(0)),hi=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=signed?Math.max(0,Math.ceil((d[i]+d[j]-M+D)/2)):0,b=Math.min(3,Math.floor((d[i]+d[j]-D)/2));if(a>b)return null;lo[i][j]=lo[j][i]=a;hi[i][j]=hi[j][i]=b;}const r=d.map((z,i)=>z-lo[i].reduce((a,b)=>a+b)),es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(lo[i][j]<hi[i][j])es.push([i,j,hi[i][j]-lo[i][j]]);const solve=t=>{if(r.some((x,i)=>x<0||x>es.slice(t).reduce((s,[a,b,w])=>s+((a===i||b===i)?w:0),0)))return false;if(t===es.length)return true;const [i,j,w]=es[t];for(let a=0;a<=Math.min(w,r[i],r[j]);a++){r[i]-=a;r[j]-=a;lo[i][j]+=a;if(solve(t+1))return true;r[i]+=a;r[j]+=a;lo[i][j]-=a;}return false;};if(!solve(0))return null;return [d,lo.map((a,i)=>a.flatMap((w,j)=>j>i&&w?[[i,j,w]]:[])).flat()];};const z=(a,left,min)=>{if(a.length===n)return left===0?g(a):null;const r=n-a.length;for(let d=min;d<=Math.min(15,Math.floor(left/r));d++){let v=z([...a,d],left-d,d);if(v)return v;}return null;};return z([],2*M,0);};
const expected=[[4,7,11,14,19,22,26,29,34,37,41,44,null],[5,9,13,15,21,25,29,33,38,43,45,null,null]];
for(let s=0;s<2;s++)for(let e=0;e<=12;e++){
  const D=2*e+1;let answer=null;
  // Each pair query separates the labels of exactly eight unordered name pairs.
  for(let m=Math.max(D,Math.ceil(15*D/8));m<=45;m++)if(feasible(m,D,!!s)){answer=m;break;}
  if(answer!==expected[s][e])throw Error('fixed');
}
```

## Three lies, and a uniform fixed-order scale

The same adaptive recurrence at e=3 gives **12 adaptive** for the six names and **13 adaptive** for the twelve signed states. At the preceding depths (11 and 12) the recurrence exhausts all legal choices, while at the stated depths it constructs a tree. All still smaller depths fail total volume. The successful trees replay 1,794 and 4,536 label/error schedules:
```js
for(const [sign,q,want] of [[false,11,false],[false,12,true],[true,12,false],[true,13,true]]) {
  const a=adaptive(sign,q,3);
  if(a.ok!==want || (want && a.checked!==(sign?4536:1794))) throw Error('adaptive 3');
}
```

There is also an all-order extension of the fixed bank behind the [one-lie result](https://github.com/eliottcassidy2000/math/blob/693522bacb966a04af7368e14d92b88e52e89279/research/lagrange-slab-hidden-coordinate-fixed-one-lie-all-orders.md). Use n names with an available query for each pair and let a=e+1≥2. At fixed e the optimum number of fixed reads is
```
[a(a+1)/(2a+1)] n + O_e(1).
```
It is exactly a(a+1)n/(2a+1) when n is a positive even multiple of 2a+1, including with unknown sign. The argument applies to multigraph banks with any bounded number of physical copies; the upper constructions only use one copy per pair.

The target distance is 2a−1. There can be at most one vertex of degree below a. Among the others, degree-a vertices form an independent set, since one shared edge would make the distance at most 2a−2. If no exceptional vertex exists, and x vertices have degree a, the degree sum is at least ax+max(ax,(a+1)(n−x)), minimized at x=(a+1)n/(2a+1). If the exceptional degree is a−1, it is independent of every degree-a vertex, so the same minimum with low-side load ax+a−1 and high-side count n−1−x loses at most (a+1)/(2a+1) edges from the preceding lower bound. At multiples of 2a+1 this loss rounds away. If the exceptional degree is ≤a−2, every other degree is at least a+1, already enough when n≥2a+1.

A disjoint union of K_(a+1,a) copies gives the asserted upper bound at multiples. Low and high degrees are a and a+1; across an edge the distance is 2a−1, and all other ordinary pairs have greater distance. For sign uncertainty every ordinary distance is at most 2(a+1); even one block has a(a+1) reads, and two blocks provide margin for the complementary conditions for all a≥2. For general large n retain a bounded remainder of size between 2a+1 and 2(2a+1)−1 and use its complete graph, still with only O_e(1) extra reads. For two lies this gives coefficient 12/7 and the exact 24-read bank at 14 names, in contrast to the exceptional six-name sign premium.
