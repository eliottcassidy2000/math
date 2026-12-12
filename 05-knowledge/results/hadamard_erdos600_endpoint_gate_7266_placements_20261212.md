# A cap-six endpoint gate with 7,266 second-axis placements

Extending the [7,251-placement certificate](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/research/erdos600_two_contact_dual_and_7251_placements_20261212.md), the 240-edge first-axis seed and all later gates stay fixed. Three triangles with capacity profile (4,5,5) now allow 309 placements each rather than 308; one (3,5,5) triangle allows 237 rather than 225. Thus there are **7,266 second-axis placements**, and the limiting insertion gain is
```
67637/218700 + 15/810² = 33821/109350 ≈ 30.92913%.
```
The [two-contact scheme's established upper bound](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/research/erdos600_two_contact_dual_and_7251_placements_20261212.md) of 7,283 still applies to this fixed scheme. This is a construction on the tensor host, not a result on the extremal gap in #600.

The masks below retain only the original eligible quiet first-axis contacts and the same suffix chord pool. The first/second and second/later mixed-triangle exclusions used in [Heraclitus's ledger proof](https://github.com/eliottcassidy2000/math/commit/c3c3e24400959c5ed9a18a9bffe35ddf7679fb5d) are consequently unchanged, as is the third-and-later construction. Every shared-leg capacity is checked directly, not inferred by symmetry.

## Standalone replay

The first part checks the local capacities and produces the placement list. The last part builds the full 6,561-vertex depth-two graph and checks all 1,715,532 books using bitset neighborhood intersections. It reproduces the histogram (75,514; 55,308; 83,978; 251,545; 367,190; 881,997), for books one through six.

```js
const CODES=[11,20,29,38,47,56,65,74,97,127,148,171,180,189,216,225,234,255,267,276,294,300,312,337,346,352,364,431,440,449,458,473,485,501,507,516,528,534,546,552,564,592,601,616,662,671,680,689,698,707,719,725,749,758,776,785,794,803,853,871,880,889,909,936,954,963,993,1014,1032,1038,1050,1105,1111,1120,1129,1160,1169,1178,1187,1196,1202,1239,1248,1254,1266,1272,1284,1290,1315,1333,1351,1360,1369,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1588,1656,1665,1674,1683,1692,1734,1752,1770,1776,1840,1849,1858,1898,1907,1925,1931,1943,1974,1986,2004,2010,2022,2056,2077,2089,2104,2138,2147,2156,2165,2177,2183,2225,2234,2243,2261,2332,2385,2394,2403,2412,2469,2481,2487,2499,2557,2569,2645,2660,2672,2715,2733,2739,2751,2806,2815,2833,2876,2885,2894,2906,2912,2963,2972,2981,2990,3046,3058,3067,3076,3132,3141,3150,3207,3219,3225,3237,3298,3308,3374,3383,3401,3453,3459,3471,3477,3529,3538,3547,3556,3623,3635,3641,3701,3719,3855,3861,3870,3879,3955,3957,3963,4033,4042,4112,4118,4191,4197,4209,4282,4352,4364,4370,4439,4525,4534,4599,4683,4695,4847,4859,4929,4935,5005,5014,5093,5099,5177,5260,5421,5585,5667,5743,5831];
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const A=V.map((x,i)=>V.map((y,j)=>{const [a,b,c,d]=x.map((u,k)=>u-y[k]);return i!==j&&(a*b+c*c+d*d)%3===0;}));
const B=A.map(row=>row.map(Number));for(const e of CODES){const i=Math.floor(e/81),j=e%81;B[i][j]=B[j][i]=2;}
const Vtx=Array.from({length:81},(_,i)=>i), con=(a,b)=>81*Math.min(a,b)+Math.max(a,b);
const Q=new Set([83,331,88,85,740,1069,826,823,1478,1807,1564,1561,2216,2545,2302,2299,3040,4021,3778,3775,4430,4759,4516,4513,5254,6235,5992,5989]);
const z=[],th=Array(9).fill(0);
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(a%9===b%9&&((15>>(a/9|0)&1)!==(15>>(b/9|0)&1))){
 const f=a%9;
 z.push({ends:[a,b],f,k:th[f]++, legs:Vtx.filter(w=>A[a][w]&&A[b][w]).flatMap(w=>[[a,w],[b,w]])});
}
const count=(u,v)=>Vtx.reduce((s,w)=>s+ +(B[u][w]===2&&A[v][w])+ +(B[v][w]===2&&A[u][w]),0);
const mixed=0xe739ce739ce5ef7bdef7bde739ce739ce6f7bdef7bdefn;
let total=0,stat={},placements=[];
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(A[i][j])for(let k=j+1;k<81;k++)if(A[i][k]&&A[j][k]){
 const E=[[j,k],[i,k],[i,j]],cap=E.map(e=>5-count(...e));
 const test=Array.from({length:3},()=>new Uint8Array(2*81*81));
 const gate=[0,1,2].filter(t=>cap[t]===5);
 const shape=cap.slice().sort((x,y)=>x-y).join();
 const seen=Array.from({length:3},()=>new Set());
 function add(t,id,doCheck){
   if(cap[t]!==5||seen[t].has(id))throw Error("bad gate");
   const changes=[];
   for(let f=0;f<3;f++)if(t!==f){
     const a=E[t].includes(E[f][0])?0:1;
     for(const [e,w] of z[id].legs)changes.push([f,2*con(e,w)+(a^+(e>w))]);
   }
   if(changes.some(([f,q])=>test[f][q]>=cap[f])){if(doCheck)throw Error("page cap");return;}
   for(const [f,q] of changes)test[f][q]++;
   seen[t].add(id);placements.push([E[t],z[id].ends]);
 }
 if(gate.length===1){
   const i=gate[0],q=Math.min(...cap.filter((_,j)=>j!==i)),mask=[0,0x24924,0xdf7de,0xfffff][Math.min(q,3)];
   z.forEach((v,id)=>{if(mask>>v.k&1)add(i,id,true);});
 }else if(shape==="4,5,5"||shape==="3,5,5"){
  const D4=[4,14,19,24,39,44,53,73,78,99,119,124,135,145,150,155,170,175,183,188,193,198,203,208,213,218,223,229,234,239,244,249,254,259,264,269,271,279,281,286,291,299,304,306,311,317,327,332,337,352,357];
  const D3=[4,9,14,18,19,24,29,34,39,44,45,46,48,50,51,55,56,58,60,61,65,66,68,70,71,75,76,80,81,83,85,86,88,93,96,98,101,103,106,108,113,116,118,121,123,126,128,133,137,142,147,152,157,162,167,172,177,183,186,189,194,198,203,206,209,214,219,223,225,226,228,230,231,233,235,236,238,240,241,244,245,246,248,250,251,253,255,256,258,260,261,263,265,266,268,271,274,278,283,286,289,291,294,298,301,303,308,311,314,317,321,322,326,327,332,337,341,342,346,347,351,352,357];
  const drop=new Set(shape==="4,5,5"?D4:D3);
  z.forEach((_,id)=>{
    for(let g=0;g<2;g++)if(!drop.has(180*g+id))add(gate[g],id,true);
  });
 }else if(gate.length){
   const order=[...gate.filter(t=>Q.has(con(...E[t]))),...gate.filter(t=>!Q.has(con(...E[t])))];
   for(const i of order)z.forEach((_,id)=>add(i,id,false));
 }
 const local=seen[0].size+seen[1].size+seen[2].size;
 total+=local; stat[shape]=(stat[shape]??0)+local;
}
if(total!==7266)throw Error("incorrect total: "+total);


const q=6561, words=206, rows=new Uint32Array(q*words), es=[];
function physical(u,v){
 if(u===v||rows[u*words+(v>>>5)]&(1<<(v&31)))throw Error("duplicate physical edge");
 rows[u*words+(v>>>5)]|=1<<(v&31);rows[v*words+(u>>>5)]|=1<<(u&31);es.push(u*q+v);
}
const old=[];for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(A[a][b])old.push([a,b]);
function place(a,b,c,d){physical(a*81+c,b*81+d);physical(a*81+d,b*81+c);}
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(B[a][b])for(const[c,d]of old)place(a,b,c,d);
for(const [[a,b],[c,d]]of placements)place(a,b,c,d);
function pc(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
const hist=Array(7).fill(0);for(const e of es){const u=(e/q|0)*words,v=(e%q)*words;let w=0;for(let j=0;j<words;j++)w+=pc(rows[u+j]&rows[v+j]);if(!w||w>6)throw Error([e,w]);hist[w]++;}
if(es.length!==1715532||hist.slice(1).join()!=="75514,55308,83978,251545,367190,881997")throw Error(hist);
console.log(hist.slice(1));
```
