# The finite-stock seven-slope law starts at 350 and 468

In the [fixed-root 30-wrap board](https://github.com/eliottcassidy2000/math/blob/6c2d488e8862c695ba91582858b19ccd8da2c53e/research/collatz-thirty-wrap-absolute-distance-finite-capacity-441.md), let n(d) be the least number of distinct physical products giving ten-bit absolute incidence distance at least d. On the [stabilized moving-root board](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md) define the corresponding minimum on simultaneous infinite progressions on either rail. In both settings the wrap cap is on selected products, not every cell of the square.

* **Fixed root:** n(d)=7d−745 for **350≤d≤441**. In particular the exact 441-ceiling length is **2,342**. Every certificate at this range fits inside the ceiling-attaining radius 15,216,977.
* **Moving root:** n(d)=7d−972 for **468≤d≤540**. This extends [Euler's endpoint 2,808](https://github.com/eliottcassidy2000/math/blob/0f36a5253864ff0249f8c1aab5916eaa99320d65/research/collatz-moving-root-distance-540-sharp-length-2808.md) to the whole terminal interval.
* The respective linear formula is **strictly too low** at every smaller positive d. These are exact onsets, not claims about the optimal length curve further left.

## A single certificate on both stocks

For each query mask a and input difference v let [a,v] be their dot product mod 2. Unit-charge the four singleton differences in mask 228 (4,32,64,128). Half-charge the five singleton differences in mask 779 (1,2,8,256,512), and the difference 779 itself. The total weight is 7. Since the final comparison is XOR of the five, the charge of a mask is
```
popcount(a & 228) + ceil(popcount(a & 779)/2).
```
This is at most one except on exactly eight masks: 5,36,72,96,208,260,386,584, which have charge two. The 16 mask has charge zero. Thus 7d ≤ n plus the combined stock of those eight masks. That stock is 745 on the original root and 972 on the moving roots. The bound includes all physical products in the smallest original table; the only informative product outside the asserted replay radius is of mask 8, not one of the doubly charged masks.

For the earlier onsets, the replay lists different nonnegative cut charges. They give fixed n≥6d−395.5 and moving n≥6d−504. At d=349 the fixed certificate gives at least 1,699 rather than 1,698; at d=467 the moving certificate gives at least 2,298 rather than 2,297. The slope difference proves strictness to the left as well. In general any nonnegative cut weights w_v give the elementary certificate `n≥d sum(w_v)−sum_a cap(a)*(sum_v w_v[a,v]−1)_+`. This calculation explains the finite-stock penalty rather than rounding the unlimited-mask result.

## Exact witnesses

The inverse optimization produced small integer multiplicity vectors. The replay checks each one by counting all 1,023 nonzero differences. Linear interpolation between listed vectors is used **only** at integer points; it is a proof because capacities and distance inequalities are linear. For the fixed root one takes any required number of *distinct* products of that mask in the factored census. For moving roots the stable integer product stock is jointly factored by the [same-progression CRT lift](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md), on both rails. No product is used twice through different factorizations. All arithmetic in the certificate is small enough for exact integers in this JavaScript replay; no solver is needed.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const R=15216977;
const pop=x=>x.toString(2).replace(/0/g,"").length;
const par=x=>pop(x)%2;
const P=new Set();
for(const m of M) for(let j=1;j<=30;j++)
 for(let x=j*m;x<j*(m+12)&&x<31*M[0];x++) P.add(x);
const bank={}, full={}, ideal={};
for(const x of P){
 const a=M.reduce((s,n,i)=>s|((((x%n)^(x%(n+12)))&1)<<i),0);
 if(!a)continue;
 ideal[a]=(ideal[a]??0)+1;
 let k=Math.floor(Math.sqrt(x)),lo=Math.ceil(x/(M[0]-1));
 while(k>=lo&&x%k) k--;
 if(k>=lo){
  full[a]=(full[a]??0)+1;
  if(x/k<=R)(bank[a]??=[]).push([k,x/k]);
 }
}
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
if(JSON.stringify(Object.keys(ideal).map(Number))!==JSON.stringify(A))throw Error('palette');
const fixed=A.map(a=>full[a]), physical=A.map(a=>bank[a].length), moved=A.map(a=>ideal[a]);
const two=[5,36,72,96,208,260,386,584];
const w7=a=>pop(a&228)+Math.ceil(pop(a&779)/2);
if(A.some(a=>w7(a)>2)||JSON.stringify(A.filter(a=>w7(a)===2))!==JSON.stringify(two))throw Error('charge seven');
const tax=(cap,w,s)=>A.reduce((z,a,i)=>z+Math.max(0,w(a)-s)*cap[i],0);
if(tax(fixed,w7,1)!==745||tax(moved,w7,1)!==972)throw Error('stock charge');
const W4=[[1,2],[2,1],[4,4],[8,2],[16,1],[32,2],[64,2],[128,3],[146,1],[256,2],[512,2],[779,2]];
const W2=[[1,1],[2,1],[4,1],[8,1],[16,1],[32,1],[64,1],[128,2],[256,1],[512,1],[895,1]];
const cost=W=>a=>W.reduce((z,[v,k])=>z+k*par(v&a),0);
if(W4.reduce((z,[,k])=>z+k,0)!==24||W2.reduce((z,[,k])=>z+k,0)!==12)throw Error('weight');
if(tax(fixed,cost(W4),4)!==1582||tax(moved,cost(W2),2)!==1008)throw Error('onset bound');
const K0 = new Map([
 [350,[0,18,105,22,98,0,135,45,0,12,0,156,68,0,51,34,126,82,86,81,49,12,0,74,101,48,61,69,58,114]],
 [351,[29,0,105,23,98,49,14,64,0,12,3,156,66,0,51,35,126,81,88,81,0,105,0,74,101,38,115,69,58,71]],
 [352,[0,19,105,24,98,0,136,46,0,12,0,156,70,0,51,36,126,86,84,81,49,13,0,74,101,49,61,69,58,115]],
 [353,[50,17,105,25,98,33,100,0,0,14,0,156,71,7,51,30,126,83,88,81,16,0,47,74,101,0,111,69,58,115]],
 [354,[20,0,105,26,98,0,116,67,0,12,0,156,72,0,51,38,126,90,82,81,49,15,0,74,101,50,62,69,58,115]],
 [355,[0,10,105,27,98,0,77,54,0,16,11,156,62,0,51,39,126,85,88,81,49,75,0,74,101,57,115,69,58,56]],
 [357,[58,0,105,29,98,0,69,64,0,27,0,156,75,15,51,26,126,87,88,81,40,27,0,74,101,9,115,60,58,115]],
 [359,[0,55,56,31,98,0,135,0,0,31,19,156,58,0,51,43,126,100,77,81,0,70,47,74,101,50,115,69,58,67]],
 [361,[1,0,105,33,98,0,135,64,0,22,0,156,79,23,51,22,126,91,88,81,49,22,0,74,101,66,53,69,58,115]],
 [362,[24,0,105,34,98,0,112,75,0,12,0,156,80,0,51,46,126,106,74,81,49,23,0,74,101,54,66,69,58,115]],
 [363,[0,20,83,35,98,0,88,51,0,39,1,156,80,26,51,21,126,108,73,81,27,94,0,74,101,54,115,69,58,67]],
 [364,[0,22,84,36,98,0,182,0,0,41,0,156,82,29,51,19,126,110,72,81,28,0,47,74,101,50,73,69,58,114]],
 [365,[0,0,105,37,98,0,136,69,0,21,25,156,58,0,51,49,126,95,88,81,49,26,0,74,101,72,51,69,58,115]],
 [366,[0,19,85,38,98,0,183,0,0,45,0,156,84,33,51,17,126,114,70,81,29,0,47,74,101,50,74,69,58,115]],
 [385,[0,0,104,57,98,0,183,0,0,64,0,156,103,52,51,17,126,152,51,81,48,0,47,74,101,50,93,69,58,115]],
 [386,[0,0,105,58,98,0,183,0,0,64,0,156,104,52,51,18,126,154,50,81,49,0,47,74,101,50,94,69,58,115]],
 [387,[0,0,105,59,98,0,136,81,0,31,15,156,90,0,51,71,126,117,88,81,49,48,0,74,101,84,61,69,58,115]],
 [388,[0,0,65,60,98,0,183,17,0,89,5,156,101,72,51,0,126,158,48,81,9,42,47,74,101,67,79,69,58,115]],
 [389,[7,29,102,61,98,0,77,88,0,0,0,156,107,0,51,73,126,119,88,81,46,105,0,74,101,84,115,69,58,63]],
 [411,[7,51,102,83,98,0,99,88,0,0,0,156,129,0,51,95,126,141,88,81,46,105,0,74,101,84,115,69,58,85]],
 [412,[0,0,56,84,98,0,154,34,0,105,2,156,128,96,51,0,126,201,29,81,0,104,47,74,101,84,115,69,58,86]],
 [416,[0,0,58,88,98,0,158,34,0,107,0,156,134,98,51,2,126,211,23,81,2,102,47,74,101,84,115,69,58,90]],
 [417,[31,0,81,89,98,3,102,88,0,78,135,156,0,0,51,101,126,147,88,81,22,105,0,74,101,60,115,69,58,115]],
 [439,[0,0,81,111,98,0,181,34,0,107,0,156,157,98,51,25,126,257,0,81,25,79,47,74,101,84,115,69,58,113]],
 [441,[0,0,83,113,98,0,183,34,0,107,0,156,159,100,51,25,126,259,0,81,27,77,47,74,101,84,115,69,58,115]]
]);
const K1 = new Map([
 [468,[12,24,132,24,132,0,192,0,0,36,0,216,96,36,60,36,156,120,108,108,60,0,60,96,132,48,144,84,72,120]],
 [480,[0,24,120,36,132,0,228,0,0,60,0,216,108,60,60,24,156,144,96,108,48,0,60,96,132,60,120,84,72,144]],
 [481,[0,22,121,37,132,0,228,0,0,62,0,216,109,62,60,23,156,146,95,108,49,0,60,96,132,60,121,84,72,144]],
 [503,[0,0,121,59,132,0,228,0,0,106,0,216,131,106,60,1,156,190,73,108,49,22,60,96,132,60,143,84,72,144]],
 [504,[0,0,132,60,132,0,228,0,0,96,0,216,132,96,60,12,156,192,72,108,60,12,60,96,132,60,144,84,72,144]],
 [540,[0,0,96,96,132,0,228,36,0,132,0,216,168,132,60,12,156,264,36,108,24,84,60,96,132,96,144,84,72,144]]
]);
function replay(K,segments,lo,hi,cap,C0){
 function check(d,x){
  if(x.length!==A.length||x.some((z,j)=>z<0||z>cap[j]||!Number.isInteger(z))||x.reduce((a,b)=>a+b,0)!==7*d-C0)return false;
  for(let v=1;v<1024;v++)if(x.reduce((z,k,j)=>z+k*par(v&A[j]),0)<d)return false;
  return true;
 }
 for(let d=lo;d<=hi;d++){
  let candidates=K.has(d)?[K.get(d)]:[];
  for(let [a,b] of segments)if(a<=d&&d<=b)
    candidates.push(K.get(a).map((v,j)=>(v*(b-d)+K.get(b)[j]*(d-a))/(b-a)));
  if(!candidates.some(x=>check(d,x)))throw Error('no certified bank at '+d);
 }
}
replay(K0,[[416,439],[389,411],[366,385],[354,362],[411,417],[412,416],[439,441]],350,441,physical,745);
replay(K1,[[504,540],[481,503],[468,480]],468,540,moved,972);
```

Archive transfers: [local versus global tournament support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) supplies the singleton charges, [Vitali short-cycle fibers](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) suggest testing exact overlap points rather than joining fractional intervals, and [Golay centroid pair signs](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) inspire keeping a joint signed comparison in addition to the singletons. These are observation results, not a proof that Collatz descends.
