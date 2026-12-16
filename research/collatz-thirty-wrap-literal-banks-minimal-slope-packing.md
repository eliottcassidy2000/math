# Sixteen, seventeen and eighteen slopes in three literal read banks

This answers the slope-packing question raised by the [single-slice caterpillar obstruction](https://github.com/eliottcassidy2000/math/blob/4e45664e0763b0667386d0297171d8152ceca3c4/research/fermat-collatz-petersen-lcm-square-306-wraps.md). On the fixed ten-order 30-wrap board, keep the **mask multisets** of the [37-, 61-, and 70-read codes](https://github.com/eliottcassidy2000/math/blob/803beae380de4c90457404e17989bf9c8524383f/research/collatz-thirty-wrap-absolute-literal-distance-eight-increment.md), but allow the cells to move within their respective common squares.

| Reads | Radius | Slopes in the former replay | Minimum slopes for that multiset |
|---:|---:|---:|---:|
| 37 | 22,445 | 19 | **16** |
| 61 | 23,249 | 20 | **17** |
| 70 | 23,417 | 21 | **18** |

This does not minimize over all codes of the same distance. A slope is the reduced rational coefficient of the root order in a wrap endpoint, using the common affine template. The concrete board retains its known exceptional merger phase; see the [phase audit](https://github.com/eliottcassidy2000/math/blob/dd4ab3e63ea39166ae240a548145f38bb87ea2e6/research/collatz-petersen-integer-strip-reflection-common-aperture.md). The audit does not affect the support or product checks on the concrete board.

The lower certificate is a packing of mask requirements: the sixteen required masks in the list below have pairwise disjoint sets of feasible slopes. The 61-bank adds mask 10 on a disjoint slope, and the 70-bank also adds mask 257 on another disjoint slope. We can meet each lower bound with a literal selection of distinct products. This is stronger here than just prohibiting cycles: some slopes are forced by rational compatibility before a cycle could form.

The sharing is quite limited. At slope 216/11 the 37-read bank packs masks 8, 72 and 584; their exact-pair part has only the edge {3,6} (mask 72). Slope 3024/121 packs masks 80 and 208 with just edge {4,6}. The integer slopes 21, 26, 27 each pack mask 1 together with one exact pair. In particular the packing does not try to fit a cyclic exact-pair graph into one slice.

## Exact replay

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const m1=[373421865,712896297,882633513,458290473,388852521,481436457,666604329,1036940073,543159081,1222107945];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const reduce=(a,b)=>{const d=gcd(a,b);return [a/d,b/d]};
const phi=m.map((x,i)=>reduce(m1[i]-x,m1[0]-m[0]));
const P=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]].flatMap(([a,n])=>Array(n).fill(a));
const old5=[1,5,9,10,530,386,36,260,72,584,144,48,96,128,768,1,3,386,36,260,520,584,208,48];
const old7=[1,257,3,5,5,5,9,2,10,530,386,386,386,36,36,36,260,8,520,72,584,584,584,144,208,208,48,48,48,96,128,768,768];
const arrays=[P,old5.concat(P),old7.concat(P)];
const chosen=[["21/1","26/1","27/1","252/11","336/11","208/11","216/11","3024/121","3276/121","2808/121","21/11","156/11","108/11","1008/121","336/121","144/11"],["21/1","26/1","27/1","189/11","252/11","336/11","208/11","216/11","3024/121","3276/121","2808/121","21/11","156/11","108/11","1008/121","336/121","144/11"],["16/1","21/1","26/1","27/1","189/11","252/11","336/11","208/11","216/11","3024/121","3276/121","2808/121","21/11","156/11","108/11","1008/121","336/121","144/11"]];
const W=[3,5,9,530,386,260,72,208,48,96,2,36,520,144,128,768];
for(let t=0;t<3;t++){
 const radius=[22445,23249,23417][t], T=arrays[t], want=new Set(T);
 const pack=W.concat(t>=1?[10]:[],t>=2?[257]:[]);
 if(pack.some(a=>!want.has(a)))throw Error("required masks");
 const G=new Map(), sweep=new Set();
 for(const a of m)for(let j=1;j<=30;j++)for(let p=j*a;p<j*(a+12)&&p<31*m[0];p++){
  if(sweep.has(p))continue;sweep.add(p);
  let mask=0,key="";
  for(let i=0;i<10;i++){
   const q=Math.floor(p/m[i]);
   if(q===Math.floor(p/(m[i]+12)))continue;
   const k=reduce(q*phi[i][0],phi[i][1]).join("/");
   if(key&&key!==k)throw Error("cross-slope overlap");
   key=k;mask|=1<<i;
  }
  if(!want.has(mask))continue;
  for(let x=Math.ceil(p/radius);x*x<=p;x++)if(p%x===0){
   if(!G.has(key))G.set(key,new Map());
   const row=G.get(key);
   if(!row.has(mask))row.set(mask,[]);
   row.get(mask).push([x,p/x]);break;
  }
 }
 if([...G.values()].some(row=>pack.filter(a=>row.has(a)).length>1))
  throw Error("packing failed");
 const keys=new Set(chosen[t]);
 if(keys.size!==pack.length)throw Error("too many slopes");
 for(const a of want){
  const cells=[...keys].flatMap(k=>G.get(k)?.get(a)||[]);
  if(cells.length<T.filter(x=>x===a).length)throw Error("insufficient cells");
 }
}
```

Distinct masks cannot claim the same product. Within a mask, the sweep records each integer product only once, so selecting the demanded number from the listed slopes respects the no-reread rule.
