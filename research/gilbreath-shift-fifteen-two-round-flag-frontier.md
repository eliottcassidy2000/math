# Nine Gilbreath flag reads need only two batches

The [four-class shift-15 storage/read frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) allows four actual losses and two false reports, with no physical flag reread. At 561 reserve primes it costs 11 fixed reads or nine fully adaptive reads. **Two batches already attain nine.** The first batch must contain at least three flags at that optimum. With exactly three, the first batch is unique: read all three reserve flags at site 70.

## Exact first-batch tradeoff

The first-batch size is prescribed and the second-batch size is charged in the worst case. The two rows are the two exact 561-prime incidence profiles in the linked census. The orders refer to the variable-site order in that census.

| First batch | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A: (1,0,2,2,3,3,4,4,4,2) | 12 | 12 | 12 | 10 | 10 | 10 | 10 | 10 | 10 | 11 | 11 | 12 |
| B: (2,0,2,1,3,3,4,4,4,2) | 11 | 11 | 11 | 9 | 9 | 9 | 9 | 9 | 10 | 10 | 11 | 11 |

Here only nonconstant useful flags are counted. Constant flags can instead be simulated truthfully and discarded. This cannot improve either minimum with at most two first-round reads. First batches of size above nine cannot meet the global optimum by definition. With 562 or 563 reserves the linked fixed strategies already meet the unrestricted adaptive optimum (six or zero).

## A nine-read policy

Use profile B. Write `x:j` for the j-th distinct reserve flag at site x (indices here start at 0). Read `70:0,70:1,70:2` in parallel. Only the world killing classes 1 and 2 has true ones throughout this batch; every other dangerous world gives all zeros. If three ones are reported, choose class 3 or 4 immediately. Otherwise choose exactly one of the following second batches and read it in parallel:

| First batch's ones | Second batch |
|---|---|
| 0 | 64:0, 64:1, 64:2, 11, 3, 5 |
| 1 or 2 | 64:0, 64:1, 41, 37:0, 11, 5 |

Primes without a colon are original bucket flags. At the end, choose any class not killed by any dangerous world at total distance at most two from the two reports. Harmless worlds impose no restriction. The table uses each flag at most once. At any first-batch weight, the mismatches already used depend only on the weight, not the order of the bits. The second batches cover almost the same prime contacts but spend them on different possible remaining lie budgets.

## Why enumeration is exact

Under either optimal incidence profile all vulnerable site supports have size four; the full four-loss world is therefore fixed as soon as it kills a class. Write its surviving possibilities as its full truth row and mark its four-bit killed-class mask. Identical truth columns are exchangeable, not reusable. Enumerate first-batch multiplicities, then all possible first reports from a dangerous world at distance at most two. Record the distance per world, with three meaning excluded. For each remaining multiplicity vector and distance vector, try second-batch multiplicities in increasing size: enumerate each world's binary error ball at its remaining radius. A second report is bad precisely when the bitwise union of the masks of all worlds generating it is 15. This tests selection of a survivor, not full reconstruction. Maximizing the minimum over first reports is valid because the second batch depends on that report; minimizing over first batches gives the table. The table counts *minimum total*, not minimum second batch at an average report.

The [pentagon-to-Petersen cut checks](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md) ask what one observation changes about the next query. Here a full triple is needed to gain anything in two batches, not just a single conditional parity. The [64-motif observer](https://github.com/eliottcassidy2000/math/blob/a61167ff525b92e2a21e1dbb29e38dbc002fe974/research/gilbreath-motif-read-budgets-without-trusted-count.md) separates a free side record from noisy reads; here the side record is earned by three physical reads. The [CRT bucket atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md) supplies the separate principle that exchangeability in a reduced model never creates extra physical stock. None is a primality witness or a proof of Gilbreath.

## Standalone replay of the round calculation

The truth rows and masks below come from the linked stock census. A synthetic label `10000+100*j+k` is reserve slot k at the j-th variable site. The replay computes all displayed values, keeping the separate copies of each column.

```js
const data=[
  {
    "groups": [
      [
        5,
        17,
        10900,
        10901
      ],
      [
        11,
        31,
        10000
      ],
      [
        10500,
        10501,
        10502
      ],
      [
        10400,
        10401,
        10402
      ],
      [
        41,
        10200,
        10201
      ],
      [
        3
      ]
    ],
    "worlds": [
      [
        3,
        11,
        31,
        10000
      ],
      [
        3,
        10500,
        10501,
        10502
      ],
      [
        5,
        17,
        10900,
        10901
      ],
      [
        3,
        10400,
        10401,
        10402
      ],
      [
        3,
        41,
        10200,
        10201
      ]
    ],
    "fail": [
      7,
      3,
      5,
      14,
      12
    ],
    "fi": 12
  },
  {
    "groups": [
      [
        10500,
        10501,
        10502
      ],
      [
        17,
        10900,
        10901
      ],
      [
        10400,
        10401,
        10402
      ],
      [
        41,
        10200,
        10201
      ],
      [
        11,
        10300
      ],
      [
        3
      ],
      [
        5
      ]
    ],
    "worlds": [
      [
        3,
        5,
        11,
        10300
      ],
      [
        3,
        10500,
        10501,
        10502
      ],
      [
        5,
        17,
        10900,
        10901
      ],
      [
        3,
        10400,
        10401,
        10402
      ],
      [
        3,
        41,
        10200,
        10201
      ]
    ],
    "fail": [
      13,
      3,
      5,
      14,
      12
    ],
    "fi": 11
  }
];

function rounds(R,t=2){
 const {groups,worlds,fail}=R,M=groups.map(g=>worlds.reduce((m,S,i)=>m|(S.includes(g[0])?1<<i:0),0)),A=groups.map(g=>g.length);
 function* pick(a,k,i=0,q=[]){if(i===a.length){if(!k)yield q.slice();return;}for(let n=0;n<=Math.min(a[i],k);n++){q.push(n);yield*pick(a,k-n,i+1,q);q.pop();}}
 function balls(m,dist,visit){
  for(let i=0;i<worlds.length;i++){
   if(dist[i]>t)continue;
   let w=m.reduce((x,b,j)=>x|((b>>i&1)<<j),0);
   function go(start,k,x){if(visit(x,i,k)===false)return false;if(k<t-dist[i])for(let j=start;j<m.length;j++)if(!go(j+1,k+1,x^(1<<j)))return false;return true;}
   if(!go(0,0,w))return false;
  }
  return true;
 }
 const expand=a=>a.flatMap((n,i)=>Array(n).fill(M[i]));
 const zero=worlds.map(()=>0);
 function good(a,d){const h=new Map();return balls(expand(a),d,(w,i)=>{let f=(h.get(w)??0)|fail[i];h.set(w,f);return f!==15;});}
 const memo=new Map();
 function tail(a,d,cap){
  const key=a+'|'+d+'|'+cap;if(memo.has(key))return memo.get(key);
  for(let k=0;k<=cap;k++)for(const b of pick(a,k))if(good(b,d)){const z=[k,b];memo.set(key,z);return z;}
  memo.set(key,null);return null;
 }
 const N=A.reduce((a,b)=>a+b,0), out=[];
 for(let n=0;n<=R.fi;n++){
   let best=R.fi+1,sol=[];
   for(const a of pick(A,n)){
     const remaining=A.map((x,i)=>x-a[i]),h=new Map(), m=expand(a);
     balls(m,zero,(x,i,k)=>{if(!h.has(x))h.set(x,worlds.map(()=>t+1));h.get(x)[i]=k;});
     const ds=[...new Map([...h.values()].map(d=>[d.join(),d])).values()].filter(d=>d.reduce((f,k,i)=>k<=t?f|fail[i]:f,0)===15).sort((a,b)=>a.reduce((s,x)=>s+x,0)-b.reduce((s,x)=>s+x,0));
     let max=0, valid=true;
     for(const d of ds){const z=tail(remaining,d,best-n);if(!z){valid=false;break;}max=Math.max(max,z[0]);}
     if(valid&&n+max<=best){if(n+max<best){best=n+max;sol=[];}sol.push(a);}
   }
   out.push({n,best,sol});
 }
 return out;
}
const out=data.map(rounds0=>rounds(rounds0));
const expect=[[12,12,12,10,10,10,10,10,10,11,11,12,12],[11,11,11,9,9,9,9,9,10,10,11,11]];
if(out.some((L,i)=>L.map(x=>x.best).join()!==expect[i].join()))throw Error("bounds");
if(JSON.stringify(out[1][3].sol)!==JSON.stringify([[3,0,0,0,0,0,0]]))throw Error("first triple");
```
