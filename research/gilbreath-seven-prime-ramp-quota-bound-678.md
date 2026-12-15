# More packed phases force 874 distinct bad labels at width 100,000

Combine the [weighted ramp bounds](https://github.com/eliottcassidy2000/math/blob/81b2c2d56e4070be36aace288108d1f823c1e638/research/gilbreath-seven-prime-wheel-weighted-ramp-539-defects.md), the [three repacked long wheels](https://github.com/eliottcassidy2000/math/blob/2edf11e0d65e300e841bc7475a9c2179507a1e78/research/gilbreath-seven-prime-wheel-greedy-interior-ramp-packing.md), and the [633-budget certificate](https://github.com/eliottcassidy2000/each-problem/blob/702e58558e9233d357f936fad5cf7ea4bfa5bffc/gilbreath/sharp-tent-joint-ramp-633-defect-certificate.md). With five additional bare schedules eleven shifted weighted starts on wheel 10005, and [Weil's four-miss windows](https://github.com/eliottcassidy2000/math/blob/629ee5290ae9d9fb718b9ed846d10c1445a690fd/research/weil_gilbreath_four_miss_ramp_windows_791_certificate.md), **any omitted pair forces at least 874 distinct bad labels at q=100,000**. Thus 873 misses cannot evade the six-of-seven scale divisor condition for scales coprime to 15. This is a lower bound on the defect minimum, not an optimizing word or a prime occurrence theorem.

The smallest certified row totals are 874, 968, 984, 1026 and 1152, for pairs (23,29), (19,29), (13,23), (17,29) and (17,19), respectively. The (23,29) row charges 44 per full period per ramp and 41 in the final partial period; its total is 2(9·44+41). The new gain comes from taking the **union of the window banks**, not adding their answers: the chosen intervals come from different proofs, but are checked for disjointness in a single scheduler.

## Why overlapping quotas sometimes help

For a finite list of interval quotas [l,r] requiring at least w physical sites in that interval, the exact smallest total number of marked sites follows by sorting right endpoints. For each interval fill the deficit with the rightmost unused integer sites. To prove this, take an optimum containing the choices already made. For the present interval, replace the needed number of its uncommitted optimum sites with the newly chosen rightmost sites, pairing removed sites with sites at least as far right. Earlier intervals remain satisfied upon the already committed choices, and any later interval containing a replaced site also contains the new position because its right endpoint is no earlier. Thus the process can stay inside an optimum. This is the binary-capacity version of interval packing: do not add overlapping quotas directly, but do not automatically discard one either.

There is a concrete wheel example. On P=105, the bare one-defect frontier goes extinct in 76 moves from phase 0 and in 74 moves from phase 76. So [0,76] and [76,150] each need two bad labels. Their common endpoint can account for at most one label, so the two quotas compel **three** bad labels, while the disjoint packing of those two intervals certifies only two. In the q=100,000 bank below, exact quota covering and ordinary disjoint packing happen to agree at every pair and at both the whole-period and remainder cuts. The quantitative improvement in that bank comes from additional certified intervals, not a hidden double charge.

For a wheel P with the scale invertible, every bare extinction certificate uses an arbitrary entering gap and counts the entering label. Reflect [h,e] to [P−e−2,P−h−2] with the label-side shift. Take only intervals fully within one period, and in the final remainder only those ending before it. Sum counts on the two physically disjoint ramp prefixes. Replaying the inherited base, extra and four-miss phase tables is possible from their pinned notes; their values are included below to make the final scheduler independent of remote reads. New starts and packed intervals are checked by the same exact bitset frontier.

```js
const frontier=(ps,h0,cap,depth)=>{
const P=ps.reduce((a,b)=>a*b,1),N=BigInt(P),one=1n,mask=(one<<N)-one;let U=0n;
for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));const non=mask^U;
const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
let A=Array.from({length:depth+1},(_,j)=>Array(P).fill(j?mask:U)),G=Array.from({length:depth+1},()=>Array(P).fill(0n)),ends=Array(depth+1).fill(0);
for(let t=1;t<=cap;t++){
 const alive=Array(depth+1).fill(false),h=(h0+t)%P;
 for(let v=0;v<P;v++){let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;let prev=0n;
  for(let j=0;j<=depth;j++){const z=A[j][a]|A[j][b],w=((z<<sh[v])|(z>>rest[v]))&mask;const q=(w&U)|(prev&non);G[j][v]=q;if(q)alive[j]=true;prev=w;}}
 for(let j=0;j<=depth;j++)if(!alive[j]&&!ends[j])ends[j]=t;
 if(ends[depth])break;[A,G]=[G,A];
}
return ends;
};

function cover(A){
 const S=new Set();
 for(const [l,r,q] of A){let n=0;for(const x of S)if(l<=x&&x<=r)n++;
  for(let x=r;n<q&&x>=l;x--)if(!S.has(x)){S.add(x);n++;}
  if(n<q)throw Error("unrealizable quota");
 }
 return S.size;
}
function schedule(A){
 const d=[0];for(let i=0;i<A.length;i++){
  const [l,,w]=A[i];let j=i;while(j&&A[j-1][1]>=l)j--;
  d.push(Math.max(d[i],d[j]+w));
 }return d.at(-1);
}
function allBounds(base,extra,newer,q){
 return base.map(([a,b,...L])=>{
  const P=15*a*b,W=[];
  const add=(l,r,k)=>W.push([l,r,k],[P-r-2,P-l-2,k]);
  for(let i=0;i<8;i++){const h=Math.floor(i*P/8);add(h,h+L[i],1);}
  for(const [i,j,h,...zs] of extra)if(i===a&&j===b)for(let k=0;k<zs.length;k++)if(zs[k])add(h,h+zs[k],k+1);
  for(const [i,j,p,Z] of newer)if(i===a&&j===b){if(p!==P)throw Error("wrong wheel");for(const [l,r] of Z)add(l,r,1);}
  const A=W.filter(([l,r])=>0<=l&&r<P).sort((a,b)=>a[1]-b[1]),B=A.filter(z=>z[1]<q%P),n=Math.floor(q/P);
  const ca=cover(A),cb=cover(B),sa=schedule(A),sb=schedule(B);
  return [a,b,P,sa,sb,ca,cb,2*(n*sa+sb),2*(n*ca+cb)];
 }).sort((a,b)=>a.at(-1)-b.at(-1));
}const base=[[7,11,37,48,46,38,35,48,50,37],[7,13,37,37,61,48,35,38,61,48],[7,17,37,38,61,48,35,37,61,48],[7,19,37,48,61,38,35,48,61,37],[7,23,37,48,61,37,35,48,61,38],[7,29,37,37,61,48,35,38,61,48],[11,13,82,62,70,60,82,70,54,70],[11,17,86,77,90,72,83,62,54,60],[11,19,97,72,54,77,83,60,90,62],[11,23,97,60,54,62,83,72,90,77],[11,29,97,62,90,60,83,77,54,72],[13,17,90,151,112,117,102,78,112,88],[13,19,127,126,112,151,102,88,138,78],[13,23,144,88,112,78,102,126,138,162],[13,29,144,78,138,88,102,162,112,126],[17,19,184,173,179,144,226,204,144,163],[17,23,178,191,212,217,237,242,226,153],[17,29,202,303,282,279,300,213,224,304],[19,23,232,259,247,264,229,249,265,242],[19,29,288,280,338,306,317,295,318,280],[23,29,349,338,420,365,377,402,333,468]],old=[[23,29,0,349,428,612],[23,29,1250,338,440,557],[23,29,2501,420,527,649],[23,29,3751,365,471,663],[19,29,0,288,417,516],[19,29,1033,280,332,474],[17,29,0,202,345,427],[19,23,0,232,288,384]],bonus=[[23,29,350,578,651,688],[23,29,929,343,503,620],[23,29,1273,329,510,543],[23,29,1603,360,587,609],[23,29,1964,404,518,563],[23,29,2369,492,579,609],[23,29,2862,418,506,606],[23,29,3281,392,615,733],[23,29,3674,343,467,536],[23,29,4018,396,463,555],[23,29,4415,344,584,692]],packed=[[17,29,7395,[[0,202],[203,457],[458,681],[682,979],[980,1227],[1228,1464],[1465,1748],[1749,1992],[1993,2242],[2243,2548],[2549,2739],[2740,2952],[2953,3218],[3219,3454]]],[19,29,8265,[[0,288],[289,573],[574,840],[841,1102],[1103,1389],[1390,1687],[1688,1986],[1987,2283],[2284,2556],[2557,2850],[2851,3129],[3130,3412],[3413,3696],[3697,4016]]],[23,29,10005,[[0,349],[350,928],[929,1272],[1273,1602],[1603,1963],[1964,2368],[2369,2861],[2862,3280],[3281,3673],[3674,4017],[4018,4414],[4415,4759]]],[13,29,5655,[[0,144],[145,258],[259,394],[395,534],[535,648],[649,784],[785,924],[925,1038],[1039,1174],[1175,1314],[1315,1428],[1429,1564],[1565,1704],[1705,1818],[1819,1954],[1955,2094],[2095,2208],[2209,2344],[2345,2484],[2485,2598],[2599,2734]]],[17,23,5865,[[0,178],[179,353],[354,564],[565,724],[725,924],[925,1146],[1147,1346],[1347,1512],[1513,1714],[1715,1924],[1925,2130],[2131,2310],[2311,2484],[2485,2697]]],[19,23,6555,[[0,232],[233,450],[451,690],[691,930],[931,1147],[1148,1420],[1421,1647],[1648,1885],[1886,2138],[2139,2394],[2395,2685],[2686,2929],[2930,3175]]],[11,29,4785,[[0,97],[98,165],[166,262],[263,330],[331,427],[428,495],[496,592],[593,660],[661,757],[758,825],[826,922],[923,990],[991,1087],[1088,1155],[1156,1252],[1253,1320],[1321,1417],[1418,1485],[1486,1582],[1583,1650],[1651,1747],[1748,1815],[1816,1912],[1913,1980],[1981,2077],[2078,2145],[2146,2242],[2243,2310]]],[17,19,4845,[[0,184],[185,388],[389,549],[550,697],[698,881],[882,1092],[1093,1284],[1285,1474],[1475,1639],[1640,1822],[1823,1969],[1970,2239]]]];
const four=[[7,11,0,0,0,0,98],[7,13,0,0,0,0,102],[7,17,0,0,0,0,112],[7,19,0,0,0,0,117],[7,23,0,0,0,0,117],[7,29,0,0,0,0,117],[11,13,0,0,0,0,163],[11,17,0,0,0,0,172],[11,19,0,0,0,0,187],[11,23,0,0,0,0,204],[11,29,0,0,0,0,233],[13,17,0,0,0,0,202],[13,19,0,0,0,0,232],[13,23,0,0,0,0,251],[13,29,0,0,0,0,268],[17,19,0,0,0,0,319],[17,23,0,0,0,0,374],[17,29,0,0,0,0,447],[19,23,0,0,0,0,454],[19,29,0,0,0,0,595],[23,29,0,0,0,0,717],[23,29,1000,0,0,0,804],[23,29,2001,0,0,0,740],[23,29,3001,0,0,0,659],[23,29,4002,0,0,0,716],[19,29,826,0,0,0,539],[19,29,1653,0,0,0,564],[19,29,2479,0,0,0,647],[19,29,3306,0,0,0,575],[17,29,800,0,0,0,514],[17,29,1600,0,0,0,462],[17,29,2400,0,0,0,503],[19,23,655,0,0,0,480],[19,23,1311,0,0,0,469],[19,23,1966,0,0,0,489],[19,23,2622,0,0,0,430],[17,23,750,0,0,0,368],[17,23,1500,0,0,0,412],[13,29,700,0,0,0,266],[13,29,1400,0,0,0,304]];
const result=allBounds(base,old.concat(bonus,four),packed,100000);
if(String(result.slice(0,5).map(r=>r.at(-1)))!=="874,968,984,1026,1152"||
 result.some(r=>r.at(-1)!==r.at(-2)))throw Error(JSON.stringify(result));
for(const [a,b,h,...L] of bonus){
 if(String(frontier([3,5,a,b],h,L.at(-1),2))!==String(L))throw Error("weighted phase "+h);
}
for(const [a,b,P,Z] of packed)for(const [h,e] of Z){
 if(P!==15*a*b||frontier([3,5,a,b],h,e-h,0)[0]!==e-h)throw Error("bare phase "+[a,b,h,e]);
}
if(String(frontier([3,5,7],0,76,1))!=="37,76"||frontier([3,5,7],76,74,1)[1]!==74)throw Error("overlap example");
const W=[[0,76,2],[76,150,2]];if(cover(W)!==3||schedule(W)!==2)throw Error("overlap capacity");
```
