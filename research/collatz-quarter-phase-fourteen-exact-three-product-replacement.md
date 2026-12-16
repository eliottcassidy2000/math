# Exact three-product replacement around the quarter-phase 7708 seam

Starting from the [two-row replacement bank](https://github.com/eliottcassidy2000/math/blob/d38e5d87ab78bf31be6e60a1422495bc399c161f/research/collatz-quarter-phase-fourteen-two-row-replacement.md), delete both physical products in phase 7708 and allow any one of the other twelve to be replaced. Keeping the other eleven physical products fixed, the exact smallest fourteen-product crops are **12,433,727 plus** and **12,438,412 minus**, improvements of **20,456** and **853**. Both attain with the third removal chosen as the first listed phase-7316 query. The new factor pairs are:

```
plus:  (8252014,12355967), (8955989,12419310), (12432874,12433727)
minus: (8255315,12347539), (8946621,12428804), (12424682,12438412)
```

In each witness exactly one original phase-7708 product returns. At the one-smaller cap no choice of the additional removed product works, even allowing all integer products in the square. This is sharp in this neighborhood, not over all fourteen-read banks or a Collatz descent result.

## Exact search

The twenty-bit quotient signature is constant on intervals whose endpoints are named-order multiples. All orders are odd, so comparing two remainder parities cancels the product parity. For each deletion choice, coarsen every signature to its coverage mask on the still-unmet order pairs. A deficit of three means every added read must cover it. A deficit of two means at least one of the first two must cover it, and so must the third unless both of the first two do. These checks and the uncovered deficit-one pairs give the full list of ordered mask multisets. The only remaining constraint is the stock of distinct physical products in the corresponding intervals, excluding fixed queries. Factoring by the smaller factor counts that stock up to three. Different masks cannot share a product. The witness replay independently checks all 190 pair distances.

## Replay (JavaScript)

```js
const data=[[297,[3289084279593,3690192118569,1684652923689,2486868601641,1885206843177,2887976440617,2085760762665,2587145561385,1183268124969,1283545084713],[[7316,null,null,null,null,[[12045587,12180830],[12067001,12159214],[12072426,12153750]]],[7488,null,null,null,null,[[12219903,12289359],[12233767,12275432]]],[7544,null,null,null,null,[[12289451,12311199]]],[7708,null,null,null,null,[[12412453,12454183],[12432874,12433727]]],[3612,null,null,null,null,[[8469827,8552722]]],[7224,null,null,null,null,[[12033551,12039684]]],[3864,null,null,null,null,[[8716600,8890397]]],[2392,null,null,null,null,[[6901193,6951334]]]],[[11134367,11153125],[10820892,11150027]]],[1227,[3288155610315,3689150196939,1684177263819,2486166437067,1884674557131,2887161023691,2085171850443,2586415083723,1182934030539,1283182677195],[[7316,null,null,null,null,[[12070966,12151788],[12087516,12135150],[12100969,12121659]]],[7488,null,null,null,null,[[12233151,12272584],[12244478,12261231]]],[7544,null,null,null,null,[[12269521,12327715]]],[7708,null,null,null,null,[[12423830,12439265],[12424682,12438412]]],[3612,null,null,null,null,[[8508925,8511019]]],[7224,null,null,null,null,[[12006230,12063674]]],[3864,null,null,null,null,[[8754256,8849656]]],[2392,null,null,null,null,[[6905315,6945223]]]],[[11135891,11148450],[10824920,11142731]]]];
function fixed(railid,drops){
 const [r,m,w,e]=data[railid],W=m.concat(m.map(x=>x+12));
 const cells=w.filter(x=>!drops.includes(x[0])).flatMap(x=>x[5]).concat(e);
 const bad=[];
 for(let i=0;i<20;i++)for(let j=0;j<i;j++){
   const d=3-cells.reduce((s,[a,b])=>s+(((a*b%W[i])^(a*b%W[j]))&1),0);
   if(d>0)bad.push([i,j,d]);
 }
 return {r,W,cells,bad};
}
function signatures(W,cap){
 const range=cap*cap, Q=Array(20).fill(1), M=W.slice(), out=new Map();let low=1,S=0;
 while(low<=range){let hi=Math.min(...M,range+1);
   if(hi>low){let t=out.get(S);if(!t){t=[];out.set(S,t)} t.push([low,hi]);}
   for(let i=0;i<20;i++)if(M[i]===hi){S^=1<<i;M[i]=++Q[i]*W[i];}
   low=hi;
 }
 return out;
}
function mask(S,bad){let k=0n; for(let i=0;i<bad.length;i++)if(((S>>bad[i][0])^(S>>bad[i][1]))&1)k|=1n<<BigInt(i);return k;}
function factor(l,h,C,seen,k){
 let out=[];for(let x=Math.ceil(l/C);x<=Math.min(C,Math.floor(Math.sqrt(h-1)));x++){
   let u=Math.max(x,Math.ceil(l/x)), v=Math.min(C,Math.floor((h-1)/x));
   for(let y=u;y<=v;y++)if(!seen.has(x*y)){seen.add(x*y);out.push([x,y]);if(out.length>=k)return out;}
 }return out;
}
function mix3(i,j,cap){
 const f=fixed(i,[7708]); f.cells.splice(j,1);
 if(f.cells.some(a=>Math.max(...a)>cap))return null;
 f.bad=[];for(let a=0;a<20;a++)for(let b=0;b<a;b++){const d=3-f.cells.reduce((s,[x,y])=>s+(((x*y%f.W[a])^(x*y%f.W[b]))&1),0);if(d>0)f.bad.push([a,b,d]);}
 if(f.bad.length>30)throw Error('mask width');
 const b=new Map(), need2=f.bad.reduce((v,x,j)=>x[2]===2?v|(1<<j):v,0),need3=f.bad.reduce((v,x,j)=>x[2]===3?v|(1<<j):v,0),full=(1<<f.bad.length)-1;
 for(let [S,t] of signatures(f.W,cap)){const k=Number(mask(S,f.bad));if((k&need3)!==need3)continue;if(!b.has(k))b.set(k,[]);b.get(k).push(...t);}
 const keys=[...b.keys()], combos=[], need=need2|need3;
 for(let a=0;a<keys.length;a++)for(let v=a;v<keys.length;v++){
  let x=keys[a],y=keys[v];if(((x|y)&need)!==need)continue;
  let req=(full&~(x|y))|(need&~(x&y));
  for(let w=v;w<keys.length;w++)if((keys[w]&req)===req)combos.push([x,y,keys[w]]);
 }
 if(!combos.length)return null;
 const K=new Set(combos.flat()), avail=new Map(), blocked=new Set(f.cells.map(([x,y])=>x*y));
 for(let k of K){
  const found=new Set(blocked),rows=[];
  for(let [l,h] of b.get(k)){rows.push(...factor(l,h,cap,found,3-rows.length));if(rows.length>=3)break;}
  avail.set(k,rows);
 }
 for(let row of combos)if(row.every(x=>avail.get(x).length>=row.filter(y=>x===y).length)){
  const chosen=[];const a=new Map();for(const x of row){const k=a.get(x)??0;a.set(x,k+1);chosen.push(avail.get(x)[k]);}
  return {j,cap,chosen,rows:f.cells,bad:f.bad,combos:combos.length};
 }
 return null;
}

for(const [i,R] of [[0,12433727],[1,12438412]]){
 if(Array.from({length:12},(_,j)=>mix3(i,j,R-1)).some(Boolean))throw Error('smaller crop');
 const ans=mix3(i,0,R),{W}=fixed(i,[]);
 const P=ans.rows.concat(ans.chosen).map(([x,y])=>{if(x<1||y<1||Math.max(x,y)>R)throw Error('physical');return x*y});
 if(P.length!==14||new Set(P).size!==14)throw Error('distinct');
 for(let j=0;j<20;j++)for(let k=0;k<j;k++)if(P.reduce((s,p)=>s+(((p%W[j])^(p%W[k]))&1),0)<3)throw Error('distance');
}
```
