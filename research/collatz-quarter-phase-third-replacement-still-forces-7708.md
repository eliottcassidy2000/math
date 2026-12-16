# A third free row still forces the second 7708 product

In the [two-replacement T=1 quarter-phase crop](https://github.com/eliottcassidy2000/math/blob/d38e5d87ab78bf31be6e60a1422495bc399c161f/research/collatz-quarter-phase-fourteen-two-row-replacement.md), also allow one of the two rows in the phase-7708 window to be replaced. Thus eleven raw rows keep their windows, with exactly one pinned row at 7708, and three rows may be chosen freely. The optimal square caps are **unchanged**: 12,454,183 plus and 12,439,265 minus.

At cap one below either value there are fifteen still-deficient pairs of table orders after the eleven pinned reads. Compress any new product's signature to just those pairs. The entire product range has 373 relevant projected signatures on either rail, and only one unordered triple of them completes the 190 distance constraints **even if factorability is relaxed**. Each signature in this triple occupies a single interval:

```
plus:
[120653237963328,120653237964095]
[124182986946531,124182986947046]
[154586961140871,154586961141434]

minus:
[120619171656384,120619171657151]
[124147924018713,124147924019228]
[154543313684805,154543313685368]
```

The third interval is precisely phase 7708. It has no second product in the square: the only available product is already pinned. Monotonicity rules out every smaller cap. The known two-replacement witness attains the stated cap by continuing to use a second 7708 product. This does not rule out changing a fourth row, or an entirely different set of pinned windows.

The integer-product signatures are constant between successive multiples of any of the twenty orders. The replay groups these intervals by their projected signatures. For a first two candidate signatures, a pair missing two separations must already occur in their union, and must occur in the third read unless both first reads hit it. A pair missing one separation outside their union must occur in the third read. This tests every triple on the reduced menu without requiring factors before deciding which products may suffice.

```js
const ids=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++)ids.push([i,j]);
const word=(P,O)=>O.reduce((s,m,i)=>s+((Math.floor(P/m)%2)<<i),0);
const baseRows=[[297,[3289084279593,3690192118569,1684652923689,2486868601641,1885206843177,2887976440617,2085760762665,2587145561385,1183268124969,1283545084713],[[7316,146725247496819,146725247497527,3,12180830,[[12045587,12180830],[12067001,12159214],[12072426,12153750]]],[7488,150174774912084,150174774912708,2,12289359,[[12219903,12289359],[12233767,12275432]]],[7544,151297876861329,151297876861821,1,12311199,[[12289451,12311199]]],[7708,154586961140871,154586961141435,2,12454183,[[12412453,12454183],[12432874,12433727]]],[3612,72440075718780,72440075719116,1,8552722,[[8469827,8552722]]],[7224,144880151437560,144880151438232,1,12039684,[[12033551,12039684]]],[3864,77494034489949,77494034490201,1,8890397,[[8716600,8890397]]],[2392,47972497541397,47972497541553,1,6951334,[[6901193,6951334]]]],[[11134367,11153125],[10820892,11150027]]],[1227,[3288155610315,3689150196939,1684177263819,2486166437067,1884674557131,2887161023691,2085171850443,2586415083723,1182934030539,1283182677195],[[7316,146683819786953,146683819787661,3,12151788,[[12070966,12151788],[12087516,12135150],[12100969,12121659]]],[7488,150132373231932,150132373232556,2,12272584,[[12233151,12272584],[12244478,12261231]]],[7544,151255158074499,151255158074991,1,12327715,[[12269521,12327715]]],[7708,154543313684805,154543313685369,2,12439265,[[12423830,12439265],[12424682,12438412]]],[3612,72419622344244,72419622344580,1,8511019,[[8508925,8511019]]],[7224,144839244688488,144839244689160,1,12063674,[[12006230,12063674]]],[3864,77472154135719,77472154135971,1,8849656,[[8754256,8849656]]],[2392,47958952560207,47958952560363,1,6945223,[[6905315,6945223]]]],[[11135891,11148450],[10824920,11142731]]]];
function opt(row, cap){
 const [rail,m,windows,extra]=row,O=m.concat(m.map(x=>x+12));
 const fixed=windows.flatMap(w=>w[0]===7708?[w[5][1]]:w[5]);
 const need=ids.map(([i,j])=>3-fixed.reduce((s,[a,b])=>s+((Math.floor(a*b/O[i])^Math.floor(a*b/O[j]))&1),0)).flatMap((d,k)=>d>0?[[...ids[k],d]]:[]);
 let req=[0n,0n,0n];for(let i=0;i<need.length;i++){const [a,b,d]=need[i];for(let j=0;j<d;j++)req[j]|=1n<<BigInt(i);}
 const Y=new Map(),st=new Set([1,cap*cap+1]);
 for(const m of O)for(let z=m;z<=cap*cap;z+=m)st.add(z);
 const t=[...st].sort((a,b)=>a-b);
 for(let i=0;i<t.length-1;i++){const w=word(t[i],O),s=need.reduce((z,[a,b],k)=>z|(BigInt(((w>>a)^(w>>b))&1)<<BigInt(k)),0n);if((s&req[2])!==req[2]||!s)continue;
 if(!Y.has(s))Y.set(s,{s,ints:[],stock:null});Y.get(s).ints.push([t[i],t[i+1]-1]);}
 const M=[...Y.values()],used=new Set(fixed.map(([a,b])=>a*b));
 function inventory(c){
 if(c.stock)return c.stock;const got=new Map();c.stock=got;
 for(const [l,h] of [...c.ints].sort((a,b)=>(b[1]-b[0])-(a[1]-a[0]))){
   let start=Math.ceil(l/cap),end=Math.min(cap,Math.floor(Math.sqrt(h)));
   for(let x=start;x<=end;x++){
    let a=Math.max(x,Math.ceil(l/x)),b=Math.min(cap,Math.floor(h/x));for(let y=a;y<=b;y++)if(!used.has(x*y)){got.set(x*y,[x,y]);if(got.size>=3)return got;}
   }
 }
 return got;
 }
 let combos=0,only=[];
 for(let i=0;i<M.length;i++)for(let j=i;j<M.length;j++){
  const a=M[i],b=M[j],u=a.s|b.s,v=a.s&b.s;if((u&req[1])!==req[1])continue;
  const required=(req[0]&~u)|(req[1]&~v);
  for(let k=j;k<M.length;k++){
   const c=M[k];if((c.s&required)!==required)continue;combos++;only.push([a,b,c].map(v=>v.ints.map(([l,h])=>[l,h])));
   const out=[],P=new Set();for(const l of [a,b,c]){
    const t=[...inventory(l)].find(([p])=>!P.has(p));if(!t)break;P.add(t[0]);out.push(t[1]);
   }
   if(out.length===3)return {rail,cap,fixed,out,combos,M:M.length,n:need.length};
  }
 }
 return {rail,cap,combos,M:M.length,n:need.length,only};
}
for(const [i,R] of [12454182,12439264].entries()){
 const v=opt(baseRows[i],R),w=baseRows[i][2].find(x=>x[0]===7708);
 if(v.out||v.n!==15||v.M!==373||v.combos!==1)throw Error(JSON.stringify(v));
 const tail=v.only[0].at(-1);
 if(tail.length!==1||tail[0][0]!==w[1]||tail[0][1]!==w[2]-1)throw Error("7708 was not forced");
}
```
