# Exact grouped-center budgets at 256, 1024 and 4096, and the true limiting slope

For length 888D and distance 192D on the widened board under the same **grouped nonexceptional-prime CRT center model**, the lower certificate is attained at three more genuine widenings:

| D | Additional centers, plus | Additional centers, minus |
|---:|---:|---:|
| 256 | 83,224 | 83,222 |
| 1024 | 332,893 | 332,893 |
| 4096 | 1,331,569 | 1,331,569 |

These do not count the forced 72D centers. On both rails, at 256, pinning the old mask vector scaled by D cannot hit the new optimum: **at least 21 more centers** are necessary. This concerns price-four center selection and actual distinct products, not the minimum square-root aperture.

There is also a single reusable **integer inventory increment** with width increment Q=9,513,504 and additional-center increment **3,092,748,912**. As an immediate consequence, the true optimal center count (not just its cut lower bound) has leading coefficient **650831/2002** on both rails. The exact 30-exponent stage of the cut certificate is not asserted to be the period of the optimum at all widths.

## Why the increment certifies the slope

Use the [exact center census and cut price](./collatz-widened-center-price-exact-period-thirty.md), with the [integer-attainment contract](./collatz-widened-exact-center-budgets-at-4-16-64.md). A center type is its **entire** vector of available mask multiplicities. Keep this vector fixed on each denominator/endpoint class before counting centers. Each interval endpoint is affine in D; all its slopes have denominator dividing Q. The endpoint order is fixed for every D≥1. Increasing D by Q moves each endpoint by an integer and adds exactly its width increment times the Euler-totient density of each reduced-denominator lattice. Equivalently, to get the increment's inventory, set D=Q and set the endpoint intercepts to zero, retaining the same interval masks. Leading slopes that coincide contribute zero width in this calculation. This recurrence applies to the mandatory stock vector and to every fresh center type, not just to the sum of their prices.

The replay proves the resulting increment inventory is identical on the two rails and gives integer read and center choices at that increment's stock. It covers distance 192Q using length 888Q, saturating its own cut bound. For any positive base width, add this inventory any number of times; the per-type counts, length and every code distance add, with distinct physical products chosen from the new stock. The common-root CRT lift applies as in the cited source. The increment is a stock recurrence, not itself a claim that Q is a genuine merger widening. When the endpoint width is a genuine power of four, it uses that endpoint's actual stock and actual merger orders.

To see the slope for all genuine widths, work on the finitely many residue classes modulo Q reached by powers of four. Use one feasible base bank on each residue class (for example the original distance-eight bank repeated to length 888D, with enough products since the mask stock scales by D). Adding the increment yields a feasible upper bound of (650831/2002)D+O(1) on each residue class. The previous cut lower bound has the same leading coefficient. For the six displayed witnesses, which already attain the cut, the increment keeps equality throughout their residue classes whenever the resulting width is genuine. Nothing here proves the cut is attained in every residue class.

## Exact pinned obstruction and replay

Let X be the old fixed read vector, B the products supplied by mandatory centers, and u give weight 2 to masks 3,5,9,48,72,208,386, weight 1 to 36,260,768, zero otherwise. For center type v of stock m, a chosen center pays at most 2+max(0,u·v−2). Hence any bank realizing DX requires
`2K ≥ u·(DX−B)−Σm max(0,u·v−2)`.
At D=256 this gives K≥83,245 on plus and K≥83,243 on minus. Moving the mask counts therefore matters already in the continuous relaxation of the pinned cover. The integer witness format below starts with all centers priced above four, and records signed changes to that starting inventory. Each selected center contributes its whole stock to the available capacities; each read consumes one product.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]), prices=A.map(a=>W.get(a)??0);
const H=new Map(),P=new Map(),Q=9513504n;
const divisors=n=>{const r=[];for(let d=1;d*d<=n;d++)if(n%d===0){r.push(d);if(d*d!==n)r.push(n/d);}return r;};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return n>1?-s:s};
const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n)||n===7502)throw Error("phase");if(n<7502)P.set(n,[...(P.get(n)??[]),i]);}
for(const [n,ids] of P)for(const d of divisors(n)) H.set(d,[...(H.get(d)??[]),[n,ids]]);
const price=v=>v.reduce((s,z,i)=>s+z*prices[i],0);
function stock(width,neg,block=false){
 const D=BigInt(width),s=neg?-1n:1n,M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
 const L=Z.map(([a,b,d])=>{
  const g=Q/(242n*BigInt(a)),v=g*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b)),w=g*12n*BigInt(b),c=block?0n:g*s*BigInt(b);
  return [D*v+c,D*(v+w)+c];
 });
 const ep=[...new Set(L.flat())].sort((a,b)=>a<b?-1:a>b?1:0);
 const base=A.map(()=>0),types=new Map();
 for(let i=0;i+1<ep.length;i++){
  const l=ep[i],h=ep[i+1];
  for(const [d,rows] of H){
   const k=Number(divisors(d).reduce((u,f)=>u+BigInt(mu(d/f))*(ceil(BigInt(f)*h,Q)-ceil(BigInt(f)*l,Q)),0n));
   if(!k)continue;if(k<0)throw Error("count");
   const v=A.map(()=>0);let seed=false;
   for(const [n,ids] of rows){let a=0;for(const i of ids)if(L[i][0]<=l&&l<L[i][1])a|=1<<i;if(a)v[A.indexOf(a)]++;if(n===4752&&a===584)seed=true;}
   if(seed){for(let j=0;j<30;j++)base[j]+=k*v[j];}
   else if(v.some(x=>x)){const key=v.join();types.set(key,(types.get(key)??0)+k);}
  }
 }
 const T=[...types].sort(([a],[b])=>a<b?-1:a>b?1:0).map(([v,k])=>[v.split(",").map(Number),k]);
 const S=price(base),B=T.reduce((s,[v,k])=>s+k*Math.max(0,price(v)-4),0);
 return {T,base,K:Math.ceil((1872*width-S-B)/4)};
}
const WIT=[{"D":256,"neg":0,"x":[8663,6144,12288,0,15913,3625,8663,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3625,0,8663,18432,0,6144,6144,18432,18432],"y":[[1,651],[18,4389],[29,7900],[31,1053],[44,410],[51,365],[60,259],[118,7630],[131,4862],[139,375],[157,1975],[199,987],[254,111],[260,183],[298,1164],[319,1243],[324,1160],[326,245],[337,3761],[364,1289],[366,1289],[402,930],[411,73],[464,153],[465,55],[473,11494],[479,179],[484,205],[506,166],[512,10],[515,3],[516,26],[527,37],[563,38],[588,103],[626,466],[647,1],[678,5576],[731,51],[742,18]]},{"D":256,"neg":1,"x":[8662,6144,12288,0,15914,3626,8662,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3626,0,8662,18432,0,6144,6144,18432,18432],"y":[[1,651],[25,221],[31,2633],[41,3949],[43,2357],[56,1316],[60,2838],[85,66],[106,2048],[118,8282],[132,95],[140,593],[157,659],[185,1317],[199,987],[208,494],[227,195],[254,111],[268,494],[305,91],[319,725],[321,516],[337,3927],[339,2193],[342,2099],[363,773],[370,249],[376,250],[381,1862],[382,331],[402,930],[411,73],[419,42],[420,26],[473,11542],[484,205],[487,20],[500,51],[506,119],[512,10],[515,3],[527,37],[531,5],[533,19],[542,4],[550,21],[563,38],[588,103],[590,16],[591,10],[627,82],[678,4827],[686,78],[688,77],[692,46],[698,48],[731,51],[742,18],[749,7],[756,53]]},{"D":1024,"neg":0,"x":[34647,24576,49152,0,63657,14505,34647,24576,0,0,0,98304,73728,0,24576,0,24576,24576,24576,73728,0,14505,0,34647,73728,0,24576,24576,73728,73728],"y":[[1,2607],[5,21968],[31,10533],[41,12774],[51,1463],[56,5266],[118,35810],[139,1504],[157,7899],[185,5266],[197,487],[199,3949],[226,502],[251,5634],[254,445],[260,195],[268,1975],[305,365],[319,4963],[323,3093],[324,4640],[328,1042],[339,8776],[342,8397],[363,3094],[364,5155],[366,5156],[381,7446],[411,296],[464,615],[465,221],[473,46265],[479,715],[484,818],[487,82],[506,379],[512,37],[515,12],[516,103],[527,148],[542,15],[548,21],[563,147],[588,410],[591,40],[657,-1],[682,22302],[735,204],[746,73],[753,26],[760,204]]},{"D":1024,"neg":1,"x":[34647,24576,49152,0,63657,14505,34647,24576,0,0,0,98304,73728,0,24576,0,24576,24576,24576,73728,0,14505,0,34647,73728,0,24576,24576,73728,73728],"y":[[1,2607],[5,21968],[31,10533],[41,12774],[51,1463],[56,5266],[118,35810],[139,1504],[157,7899],[185,5266],[197,488],[199,3949],[226,502],[251,5634],[254,445],[260,194],[268,1975],[305,365],[319,4963],[323,3093],[324,4640],[328,1042],[339,8776],[342,8397],[363,3094],[364,5155],[366,5156],[381,7446],[411,296],[464,615],[465,221],[473,46265],[479,715],[484,818],[487,82],[506,379],[512,37],[515,12],[516,103],[527,148],[542,15],[548,21],[563,147],[588,410],[591,40],[657,-1],[682,22302],[735,204],[746,73],[753,26],[760,204]]},{"D":4096,"neg":0,"x":[138588,98304,196608,0,254628,58020,138588,98304,0,0,0,393216,294912,0,98304,0,98304,98304,98304,294912,0,58020,0,138588,294912,0,98304,98304,294912,294912],"y":[[1,10426],[5,87859],[31,42130],[41,51094],[51,5851],[56,21064],[118,143234],[139,6016],[157,31597],[185,21065],[197,1951],[199,15799],[226,2004],[251,22530],[254,1774],[260,778],[268,7900],[305,1463],[319,19849],[323,12373],[324,18561],[328,4167],[339,35108],[342,33585],[363,12375],[364,20624],[366,20623],[381,29790],[411,1183],[464,2455],[465,888],[473,185061],[479,2864],[484,3273],[487,328],[506,1511],[512,148],[515,52],[516,410],[527,592],[542,58],[548,87],[563,591],[588,1636],[591,164],[657,-1],[682,89208],[735,818],[746,295],[753,104],[760,818]]},{"D":4096,"neg":1,"x":[138588,98304,196608,0,254628,58020,138588,98304,0,0,0,393216,294912,0,98304,0,98304,98304,98304,294912,0,58020,0,138588,294912,0,98304,98304,294912,294912],"y":[[1,10426],[5,87859],[31,42130],[41,51094],[51,5851],[56,21064],[118,143234],[139,6016],[157,31597],[185,21065],[197,1950],[199,15799],[226,2004],[251,22530],[254,1774],[260,778],[268,7900],[305,1463],[319,19849],[323,12373],[324,18561],[328,4167],[339,35108],[342,33585],[363,12375],[364,20624],[366,20623],[381,29790],[411,1183],[464,2455],[465,888],[473,185062],[479,2864],[484,3273],[487,328],[506,1510],[512,148],[515,52],[516,410],[527,592],[542,59],[548,87],[563,591],[588,1636],[591,164],[657,-1],[682,89208],[735,818],[746,295],[753,104],[760,818]]},{"D":9513504,"neg":0,"x":[321890976,228324096,456648192,0,591405408,134757216,321890976,228324096,0,0,0,913296384,684972288,0,228324096,0,228324096,228324096,228324096,684972288,0,134757216,0,321890976,684972288,0,228324096,228324096,684972288,684972288],"y":[[1,24216192],[25,8236800],[29,238517136],[31,97853184],[43,69232416],[51,13590720],[56,48926592],[60,105480144],[85,2471040],[118,348048360],[139,13970880],[140,21954240],[197,4530240],[199,36694944],[227,7318080],[254,4118400],[268,18347472],[305,3397680],[319,26943840],[321,19160064],[324,15976224],[326,14370048],[337,93899520],[339,81544320],[342,78008832],[363,28740096],[381,69189120],[382,12355200],[402,34594560],[411,2745600],[420,997920],[434,274560],[473,428880672],[484,7603200],[487,760320],[497,34594560],[506,4454208],[512,343200],[515,120120],[527,1372800],[542,137280],[550,720720],[563,1372800],[588,3801600],[591,380160],[626,17297280],[627,3088800],[682,207196704],[735,1900800],[746,686400],[753,240240],[760,1900800]]}];
const n0=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const u=A.map(a=>2*(W.has(a)?1:0)-Number([36,260,768].includes(a)));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
for(const o of WIT){
 const block=o.D===Number(Q), g=stock(o.D,o.neg,block), {T,base,K}=g;
 if(block&&JSON.stringify(g)!==JSON.stringify(stock(o.D,1,true)))throw Error("common block");
 const del=new Map(o.y);if(del.size!==o.y.length||o.y.some(([i,n])=>!Number.isInteger(i)||i<0||i>=T.length||!Number.isInteger(n)))throw Error("type index");
 const cap=base.slice();let total=0;
 for(let i=0;i<T.length;i++){
  const [v,m]=T[i],y=(price(v)>4?m:0)+(del.get(i)??0);
  if(y<0||y>m)throw Error("center capacity");
  total+=y;for(let j=0;j<30;j++)cap[j]+=y*v[j];
 }
 if(total!==K||o.x.reduce((a,b)=>a+b,0)!==888*o.D||o.x.some((x,j)=>x>cap[j]||x<0||!Number.isInteger(x)))throw Error("bank and cost");
 for(let v=1;v<1024;v++)if(o.x.reduce((n,x,j)=>n+x*par(v&A[j]),0)<192*o.D)throw Error("distance");
 if(block&&BigInt(K)*2002n!==650831n*Q)throw Error("block slope");
 if(o.D===256){
  const lb=dot(u,n0)*o.D-dot(u,base)-T.reduce((s,[v,k])=>s+k*Math.max(0,dot(u,v)-2),0);
  if(lb!==(o.neg?166486:166489)||Math.ceil(lb/2)-K!==21)throw Error("pinned dual");
 }
}
```

## The pinned cost is attained too

For the pinned mask vector at D=256, the exact optima are **83,245 plus and 83,243 minus**: precisely 21 beyond the movable optimum on either rail. The following extension to the same replay supplies both upper witnesses. There is also an [independent proof at larger finite powers](./collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) and an [independent integer slope increment](./collatz-widened-center-cut-attained-by-integer-period-block.md); neither is needed for the pinned-versus-movable calculation here.

```js
const A_PIN=[[1,651],[31,2633],[41,2633],[51,365],[56,1316],[85,66],[88,166],[89,85],[106,2048],[131,2499],[132,95],[133,195],[139,375],[140,593],[141,298],[142,68],[143,22],[144,394],[145,53],[146,79],[157,1975],[175,150],[176,33],[177,12],[178,197],[179,27],[180,38],[185,1317],[197,122],[199,987],[208,494],[224,11],[225,66],[226,126],[227,195],[230,15],[231,101],[254,94],[260,183],[268,494],[282,26],[283,39],[286,17],[287,96],[298,1164],[305,91],[319,768],[321,516],[323,774],[324,1160],[326,387],[328,239],[337,2417],[339,2193],[342,2099],[343,31],[353,31],[363,773],[364,1289],[366,1289],[370,249],[376,250],[381,1862],[382,331],[384,99],[393,75],[398,76],[402,930],[403,167],[407,49],[411,73],[419,42],[420,26],[421,39],[422,11],[423,27],[424,38],[434,8],[447,5],[448,13],[449,18],[460,6],[461,14],[462,20],[464,153],[465,55],[470,13],[471,19],[473,10438],[479,179],[484,205],[487,20],[497,930],[498,168],[500,51],[506,1181],[512,10],[515,3],[516,26],[523,3],[527,37],[531,5],[532,14],[533,19],[537,5],[538,12],[539,21],[542,4],[548,5],[549,13],[550,21],[563,38],[579,9],[580,13],[588,103],[590,16],[591,10],[593,14],[600,101],[625,16],[626,466],[627,82],[631,9],[647,9],[649,16],[653,17],[678,4827],[686,79],[688,77],[692,46],[698,48],[710,4],[711,7],[712,9],[716,2],[717,7],[718,10],[723,18],[728,5],[729,7],[731,51],[742,18],[749,7],[756,53],[781,4]];
for(let neg=0;neg<2;neg++){
 const {base,T}=stock(256,neg), cap=base.slice(), V=new Map(A_PIN);
 if(neg)for(const i of [319,686])V.set(i,V.get(i)-1);
 let sum=0;
 for(let i=0;i<T.length;i++){
  const [v,m]=T[i],y=(price(v)>4?m:0)+(V.get(i)??0);
  if(y<0||y>m)throw Error("pinned center stock");
  sum+=y;for(let j=0;j<30;j++)cap[j]+=y*v[j];
 }
 if(sum!==(neg?83243:83245)||cap.some((v,i)=>v<256*n0[i]))throw Error("pinned attainment");
 for(let v=1;v<1024;v++)if(n0.reduce((n,x,j)=>n+x*par(v&A[j]),0)<192)throw Error("pinned distance");
}
```
