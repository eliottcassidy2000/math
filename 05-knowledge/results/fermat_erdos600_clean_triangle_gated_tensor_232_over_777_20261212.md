# Erdős #600: gate tensor repairs by the untouched old triangles

**PROVED for the obstruction family.** The [all-axis collision](https://github.com/eliottcassidy2000/math/blob/225272cfa8b939767e22db1a4adc48440f2669ff/05-knowledge/results/erdos600_tensor_axis_repair_mixed_page_exact_cap_erdos_20261212.md) comes from selecting new edges independently along every axis. An ordered clean-edge condition prevents the collision exactly. Applying it to the [232-insertion Brouwer–Haemers repair](https://github.com/eliottcassidy2000/math/blob/5ddaad85cad4065fea831af93435903087cb49e6/05-knowledge/results/riemann_erdos600_81_merged_fiber_bulk_insertion_232_20261212.md) gives **29.8089%** new edges at tensor dimension 2 and tends to **232/777 ≈ 29.8584%** in high dimension, at the same six-page cap. Not an extremal bound or a resolution of #600.

## General composition

Let each factor have an old graph G_i whose old edges each lie in exactly one old triangle, and a set J_i of added edges. Assume every edge of G_i+J_i has a page, all books have at most B pages (same B bound in all coordinates), and no triangle contains two or more J_i edges. Mark as clean each old edge whose unique old triangle has all three edges still in exactly one page after J_i is added. Let m_i, j_i, c_i count old, added and clean edges respectively.

In the categorical product of the old graphs, keep all old edges. Add a product edge at axis i exactly when its i-th component is in J_i, all previous components are clean old edges, and all later components are old edges. The gain relative to the old count is
```
sum_i (j_i/m_i) product_(h<i) (c_h/m_h).
```
This follows by multiplying the directed counts and dividing by two in both numerator and denominator. No other choices of ordering or mask depend on the endpoints.

A product triangle cannot have two or more new edges. At the earliest new axis, two new contacts in that factor are forbidden by hypothesis. If just one contact is new there and another product edge was added at a later axis, the later edge has a clean contact at the early axis. That local triangle then puts a new page on a clean contact, a contradiction.

A new product edge has exactly the original local old-old page count of its one J_i contact; all other factors have exactly one old page. It therefore meets the cap and has a page. An old product edge retains one old page and can only gain pages via the first factor at which its contact is not clean. Indeed, each earlier clean factor cannot create a new page, and every later insertion demands a clean contact on one of the other legs at all earlier factors. Those two earlier legs are old, so membership of the clean set is constant on the unique old triangle. All extra pages of the first nonclean factor are available: its previous factors have their unique clean triangles, and its later factors use their unique old triangles. Thus the final book of an old product edge is that factor's augmented book, or one if every factor contact is clean.

In particular repeated copies of one repair give gain (j/m)(1−(c/m)^d)/(1−c/m). Varying seeds along axes cannot beat the best individual efficiency j/(m−c) within this particular prefix-gating scheme (the sum telescopes after bounding each j_i/m_i by the best efficiency times 1−c_i/m_i). This is not an upper bound on general adaptive schedules. Independent r-fold blowup preserves the gain and multiplies book sizes by r.

## The two base certificates and a deletion optimum

For the uniform mask-15 repair, the 162 quiet old edges (out of 810) are exactly the equal-tail contacts, so their unique old triangles are wholly quiet. Indeed every old triangle of this affine quadratic graph is an affine line: two noncollinear adjacent directions whose difference is isotropic would span a totally isotropic two-plane, contradicting Witt index one. Or count directly with the adjacency formula in the replay. Thus the corresponding limit is 180/(810−162)=5/18.

For Riemann's larger repair the old-book histogram at pages one through six is (70,42,76,143,234,245). Among the 270 unique old triangles exactly **11** are wholly clean, giving c=33. The two-axis count is 232*(810+33)=195576 insertions out of 810²=656100 old edges, or 16298/54675. Repeating the gate increases the fraction toward 232/(810−33).

No subset of this *fixed* 232-edge seed can improve this efficiency via shedding some insertions. To certify it, for each original triangle T list the set R_T of added edges charging any of its old edges. For a set D of discarded additions, T becomes clean iff R_T is contained in D. This is a maximum-weight closure problem: triangle reward 3*232; discarded-edge cost 777; selecting a triangle requires discarding every member of R_T. At a target 232/777, improving the efficiency is equivalent to total reward minus cost exceeding 3*232*11. The min-cut network in the replay returns 232*777, proving the maximum net reward is 3*232*270−232*777=3*232*11. A vacuous empty repair has zero denominator; all nonempty subsets obey the bound. A different repair, not contained in the seed, may improve it.

## Exact replay

The edge list is from the linked Riemann certificate. Independently checks its caps and all original triangles, the 504-node closure network, and 540 direct two-factor book counts.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const A=V.map((x,i)=>V.map((y,j)=>{const d=x.map((v,k)=>v-y[k]);return Number(i!==j&&(d[0]*d[1]+d[2]**2+d[3]**2)%3===0);}));
const groups=[[0,2],[1,7],[3,6],[5,8],[4]],masks=[511,40,173,128,62];
const group=i=>groups.findIndex(g=>g.includes(i%9));
const side=i=>((masks[group(i)]>>Math.floor(i/9))&1)^groups[group(i)].indexOf(i%9);
const codes=[11,20,29,47,56,65,97,124,127,171,180,189,216,225,234,255,267,276,282,294,300,312,
 318,337,346,364,431,440,449,458,467,473,501,507,516,528,534,546,552,564,601,662,671,680,
 689,698,707,719,725,749,758,767,776,794,803,853,871,880,909,918,936,945,954,963,993,1014,
 1032,1038,1050,1111,1120,1129,1160,1169,1178,1187,1196,1202,1214,1239,1248,1254,1266,1272,1284,1315,1330,1333,
 1351,1360,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1600,1656,1665,1674,1683,1692,1734,1752,
 1770,1776,1840,1849,1858,1898,1907,1916,1931,1943,1974,1986,1992,2004,2010,2022,2059,2077,2138,2147,2156,2165,
 2177,2183,2225,2234,2243,2252,2332,2385,2394,2403,2412,2421,2469,2481,2487,2499,2569,2587,2636,2660,2672,2715,
 2721,2733,2739,2751,2797,2876,2885,2894,2906,2912,2972,2981,2990,3058,3067,3076,3123,3132,3141,3150,3207,3219,
 3225,3237,3298,3374,3383,3401,3453,3459,3471,3477,3535,3538,3556,3623,3635,3641,3701,3719,3790,3861,3870,3879,
 3945,3963,4036,4045,4118,4130,4191,4197,4209,4291,4352,4364,4370,4439,4525,4599,4683,4695,4847,4859,4929,4935,
 5005,5014,5093,5099,5177,5263,5337,5421,5585,5667,5743,5831];
const G=A.map(r=>r.slice());
for(const z of codes){const i=Math.floor(z/81),j=z%81;ok(i<j&&!G[i][j]&&group(i)===group(j)&&side(i)!==side(j),"invalid blue edge");G[i][j]=G[j][i]=2;}
const H=[0,0,0,0,0,0,0];let red=0,blue=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(G[i][j]){
 let b0=0,b=0;for(let k=0;k<81;k++){b0+=Number(A[i][k]&&A[j][k]);b+=Number(!!(G[i][k]&&G[j][k]));}
 ok(b<=6&&b>=1,"book cap");
 if(G[i][j]===1){red++;ok(b0===1,"old cap");H[b]++;}
 else {blue++;ok(b0===6&&b===6,"blue is exactly saturated");}
}
ok(red===810&&blue===232,"wrong edge totals");
const C=A.map(r=>r.map(()=>0));let ts=[];
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(A[i][j])for(let k=j+1;k<81;k++)if(A[i][k]&&A[j][k]){
 const edges=[[i,j],[i,k],[j,k]], seen=new Set();
 for(const [x,y] of edges)for(let w=0;w<81;w++){
  if(A[x][w]&&G[y][w]===2)seen.add(Math.min(y,w)*81+Math.max(y,w));
  if(A[y][w]&&G[x][w]===2)seen.add(Math.min(x,w)*81+Math.max(x,w));
 }
 ts.push([...seen]); if(!seen.size) for(const [x,y] of edges)C[x][y]=C[y][x]=1;
}
ok(ts.length===270&&ts.filter(x=>!x.length).length===11,"clean triangles");
function opt(p,q){
 const K=codes.length,T=ts.length,N=K+T+2,S=N-2,Z=N-1,a=Array.from({length:N},()=>[]);
 const add=(u,v,c)=>{a[u].push([v,c,a[v].length]);a[v].push([u,0,a[u].length-1]);};
 for(let j=0;j<T;j++){add(S,j,3*p);for(const k of ts[j])add(j,T+codes.indexOf(k),1e9);}for(let i=0;i<K;i++)add(T+i,Z,q);
 let f=0,L=null;
 for(;;){L=Array(N).fill(-1);L[S]=0;const b=[S];for(const u of b)for(const [v,c] of a[u])if(c&&L[v]<0){L[v]=L[u]+1;b.push(v);}if(L[Z]<0)break;
 const cur=Array(N).fill(0);function push(u,C){if(u===Z)return C;for(;cur[u]<a[u].length;cur[u]++){let e=a[u][cur[u]],[v,c,rev]=e;if(c&&L[v]===L[u]+1){const t=push(v,Math.min(C,c));if(t){e[1]-=t;a[v][rev][1]+=t;return t;}}}return 0;}let x;while((x=push(S,1e9)))f+=x;
 }
 const removed=codes.filter((x,i)=>L[T+i]>=0),got=ts.filter(t=>t.every(x=>removed.includes(x))).length;
 return {f,removed,got,j:K-removed.length,den:810-3*got,diff:K*q-f};
}
ok(opt(232,777).f===232*777,"closure certificate");

// Independent direct two-factor page counts on a reproducible sample.
const old=[],clean=[],added=[];
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++){
 if(A[i][j])old.push([i,j]);if(C[i][j])clean.push([i,j]);if(G[i][j]===2)added.push([i,j]);
}
function edge(x,y){
 const [a,b]=x,[c,d]=y;
 if(A[a][c]&&A[b][d])return 1;
 if(G[a][c]===2&&A[b][d])return 2;
 if(C[a][c]&&G[b][d]===2)return 2;
 return 0;
}
let seed=4321;const draw=(lst)=>lst[(seed=(Math.imul(1664525,seed)+1013904223)>>>0)%lst.length];
for(let type=0;type<3;type++)for(let i=0;i<180;i++){
 const [a,c]=draw(type===0?old:type===1?added:clean),[b,d]=draw(type===2?added:old);
 let z=0;for(let u=0;u<81;u++)for(let v=0;v<81;v++)z+=Number(!!(edge([a,b],[u,v])&&edge([c,d],[u,v])));
 ok(z>=1&&z<=6&&(type===0||z===6),"direct two-factor book");
}
// Compare the uniform mask-15 repair's untouched contacts.
const H15=(i,j)=>((15>>(i/9|0))^(15>>(j/9|0)))&1;
const adj15=(i,j)=>A[i][j]||i%9===j%9&&H15(i,j);
let clean15=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(A[i][j]){
 let n=0;for(let k=0;k<81;k++)n+=Number(!!(adj15(i,k)&&adj15(j,k)));
 if(n===1)clean15++;ok((n===1)===(Math.floor(i/9)===Math.floor(j/9)),"equal-tail clean set");
}
ok(clean15===162,"uniform count");
console.log({cleanTriangles:11, cleanEdges:clean.length, minCut:232*777, twoFactorChecks:540});

```
