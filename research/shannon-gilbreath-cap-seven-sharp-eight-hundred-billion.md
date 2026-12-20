# Cap seven is sharp eight through a hundred billion, with exactly two witnesses

Continue [Littlewood's ten-billion staircase](https://github.com/eliottcassidy2000/math/blob/0b63ea5273c2ecaf383c62a3b3cc8bf65844f157/research/littlewood-gilbreath-cap-four-through-nine-sharp-prime-run-staircase.md) and [cap six through a trillion](https://github.com/eliottcassidy2000/math/blob/087df022d5c6a67d379e9527f73b91d9a0b009e0/research/shannon-gilbreath-cap-six-sharp-seven-trillion.md). For consecutive odd primes, all participating half-gaps at most seven, the exact longest run of positive multiples of three in the third absolute-difference row is **eight through prime starts at most 10^11**. There are exactly two attaining starts:

| Start | Half-gap word |
|---:|---|
| 456,792,191 | 45154515673 |
| 4,771,759,919 | 64272427246 |

Every third-row entry is 3 in both. The latter is a distinct tape shape, not just a reversal. Its full prime list is 4771759919,4771759931,4771759939,4771759943,4771759957,4771759961,4771759969,4771759973,4771759987,4771759991,4771759999,4771760011. All intervening omitted odd sites have been tested by trial division, not merely by a selected-site sieve.

The unit wheel mod1155 in half-gap coordinates gives lanes R=0,1,2 maximum 14,7,0 respectively; thus all eight/nine-run words are in lane zero. Catalog and exact prime sieve results:

| Length | Catalog words | CRT classes | Tested starts >2000 | Sieve survivors | All-mark-prime starts >2000 | Genuine adjacent |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 12 | 2296608 | 35497962 | 985 | 0 | 0 |
| 8 | 18 | 5384064 | 83219738 | 5385 | 8 | 2 |

For nine there is one small all-mark-prime tape, start 53, with eight missed primes. For eight, four small all-mark-prime tapes (starts 977,53,67,59) all have skipped primes. Six of the eight large all-mark-prime tapes also skip primes. Every hypothetical longer run has a length-nine prefix, so the full nine catalog suffices; there is no assumption that actual nine-runs come from the global length-fourteen equality shape.

## Exact replay

```js
const W0=1155, D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const U=x=>[3,5,7,11].every(p=>x%p!==0);
function graph(H,R){
 let G=new Map;
 for(let u=0;u<W0;u++)if(U(u))
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){
  if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a)||D(a,b,c)%3!==R)continue;
  let L=[];
  for(let d=1;d<=H;d++)if(U(u+d)&&D(b,c,d)%3===R&&D(b,c,d)!==D(a,b,c))
   L.push(1000*((u+d)%W0)+100*b+10*c+d);
  G.set(1000*u+100*a+10*b+c,L);
 }
 return G;
}
function maxwalk(G){
 let memo=new Map,active=new Set;
 function h(x){if(memo.has(x))return memo.get(x);
  if(active.has(x))throw Error('cycle');active.add(x);
  let m=0;for(let y of G.get(x))m=Math.max(m,1+h(y));
  active.delete(x);memo.set(x,m);return m;
 }
 let m=-1;for(let x of G.keys())m=Math.max(m,h(x));return m;
}
function catalog(H,R,L){
 let G=graph(H,R),out=new Map;
 function rec(v,w,k,s){
  if(!k){if(!out.has(w))out.set(w,new Set);out.get(w).add(s);return;}
  for(let u of G.get(v))rec(u,w+(u%10),k-1,s);
 }
 for(let v of G.keys()){
  let w=String(v%1000),s=(Math.floor(v/1000)-[...w].reduce((z,c)=>z+ +c,0)+W0)%W0;
  rec(v,w,L,s);
 }
 return out;
}
const expected=[[-1,-1,-1],[0,-1,-1],[0,0,0],[0,0,0],[8,0,0],[10,2,0],[14,7,0],[27,7,6],[28,9,6]];
for(let H=1;H<=9;H++)for(let R=0;R<3;R++)
 if(maxwalk(graph(H,R))!==expected[H-1][R])throw Error('wheel');
const flag=new Uint8Array(1000002),ps=[];
for(let p=2;p<flag.length;p++)if(!flag[p]){ps.push(p);for(let j=p*p;j<flag.length;j+=p)flag[j]=1;}
function least(n){for(let p of ps){if(p*p>n)return 0;if(n%p===0)return p;}throw Error('bound');}
function scan(w,phase,X){
 let o=[0];for(let g of w)o.push(o.at(-1)+2*+g);
 let os=new Set(o),A=[...phase].map(s=>{let a=2*s%1155;return a%2?a:a+1155;});
 let W=2310;
 for(let p of [13,17,19,23,29]){
  let B=[];for(let a of A)for(let j=0;j<p;j++){let b=a+j*W;if(o.every(x=>(b+x)%p))B.push(b);}
  A=B;W*=p;
 }
 const block=ps.filter(p=>p>=31&&p<2000);
 const tab=block.map(p=>{let a=new Uint8Array(p);for(let x of o)a[(p-x%p)%p]=1;return a;});
 let tested=0,live=0,allPrime=[],adj=[],maxReject=0,small=[];
 function inspect(n,recordSmall=false){
  for(let x of o){let d=least(n+x);if(d){if(!recordSmall)maxReject=Math.max(maxReject,d);return;}}
  let missing=[];for(let x=2;x<o.at(-1);x+=2)if(!os.has(x)&&!least(n+x))missing.push(x);
  if(recordSmall){small.push([n,missing]);return;}
  allPrime.push([n,missing]);if(!missing.length)adj.push(n);
 }
 for(let a of A)for(let n=a;n<=X;n+=W){if(n<=2000)continue;tested++;
  let ok=true;for(let i=0;i<block.length;i++)if(tab[i][n%block[i]]){ok=false;break;}
  if(!ok)continue;live++;inspect(n);
 }
 for(let n=3;n<=2000;n+=2)inspect(n,true);
 return {w,classes:A.length,tested,live,allPrime,adj,maxReject,small};
}

const result=[];
for(let L of [9,8])for(let [w,p] of catalog(7,0,L))result.push([L,scan(w,p,1e11)]);
const expectedResult=[[9,{"w":"376515451545","classes":94248,"tested":1456764,"live":50,"allPrime":[],"adj":[],"maxReject":238879,"small":[]}],[9,{"w":"376515451567","classes":576000,"tested":8903013,"live":252,"allPrime":[],"adj":[],"maxReject":225353,"small":[]}],[9,{"w":"765154515451","classes":48960,"tested":756738,"live":16,"allPrime":[],"adj":[],"maxReject":219629,"small":[]}],[9,{"w":"765154515673","classes":576000,"tested":8903064,"live":264,"allPrime":[],"adj":[],"maxReject":297257,"small":[]}],[9,{"w":"651545154515","classes":71400,"tested":1103607,"live":17,"allPrime":[],"adj":[],"maxReject":219629,"small":[]}],[9,{"w":"515451545156","classes":71400,"tested":1103612,"live":23,"allPrime":[],"adj":[],"maxReject":167879,"small":[]}],[9,{"w":"154515451567","classes":48960,"tested":756778,"live":15,"allPrime":[],"adj":[],"maxReject":178117,"small":[]}],[9,{"w":"545154515673","classes":94248,"tested":1456753,"live":42,"allPrime":[],"adj":[],"maxReject":178117,"small":[]}],[9,{"w":"724272427242","classes":186624,"tested":2884610,"live":86,"allPrime":[],"adj":[],"maxReject":257561,"small":[]}],[9,{"w":"724272427246","classes":171072,"tested":2644212,"live":81,"allPrime":[],"adj":[],"maxReject":241867,"small":[[53,[6,8,20,36,50,54,84,96]]]}],[9,{"w":"242724272427","classes":186624,"tested":2884588,"live":73,"allPrime":[],"adj":[],"maxReject":227399,"small":[]}],[9,{"w":"642724272427","classes":171072,"tested":2644223,"live":66,"allPrime":[],"adj":[],"maxReject":260009,"small":[]}],[8,{"w":"37651545154","classes":205632,"tested":3178346,"live":232,"allPrime":[],"adj":[],"maxReject":251257,"small":[[977,[14,36,56,86]]]}],[8,{"w":"37651545156","classes":673200,"tested":10405364,"live":703,"allPrime":[],"adj":[],"maxReject":265151,"small":[]}],[8,{"w":"76515451545","classes":149688,"tested":2313664,"live":170,"allPrime":[[7435611683,[80]]],"adj":[],"maxReject":219629,"small":[]}],[8,{"w":"76515451567","classes":1009800,"tested":15608164,"live":963,"allPrime":[[84116983403,[50,84]],[490892813,[6,80]],[87737431673,[30,86]],[22043759993,[54,84,98]]],"adj":[],"maxReject":297257,"small":[]}],[8,{"w":"65154515451","classes":114048,"tested":1762774,"live":95,"allPrime":[],"adj":[],"maxReject":219629,"small":[]}],[8,{"w":"65154515673","classes":673200,"tested":10405471,"live":710,"allPrime":[],"adj":[],"maxReject":285997,"small":[]}],[8,{"w":"51545154515","classes":142560,"tested":2203501,"live":115,"allPrime":[],"adj":[],"maxReject":187927,"small":[]}],[8,{"w":"15451545156","classes":114048,"tested":1762802,"live":105,"allPrime":[],"adj":[],"maxReject":218579,"small":[]}],[8,{"w":"54515451567","classes":149688,"tested":2313696,"live":151,"allPrime":[],"adj":[],"maxReject":294673,"small":[]}],[8,{"w":"45154515673","classes":205632,"tested":3178424,"live":208,"allPrime":[[456792191,[]]],"adj":[456792191],"maxReject":272983,"small":[]}],[8,{"w":"15123732373","classes":114240,"tested":1765822,"live":115,"allPrime":[],"adj":[],"maxReject":216481,"small":[]}],[8,{"w":"72427242724","classes":347004,"tested":5363528,"live":366,"allPrime":[[3065517053,[84]]],"adj":[],"maxReject":266599,"small":[[53,[6,8,20,36,50,54,84]]]}],[8,{"w":"24272427242","classes":265200,"tested":4099115,"live":263,"allPrime":[],"adj":[],"maxReject":301331,"small":[]}],[8,{"w":"24272427246","classes":244800,"tested":3783782,"live":250,"allPrime":[],"adj":[],"maxReject":270323,"small":[[67,[6,22,36,40,70,82]]]}],[8,{"w":"42724272427","classes":347004,"tested":5363560,"live":333,"allPrime":[],"adj":[],"maxReject":289139,"small":[]}],[8,{"w":"37323732151","classes":114240,"tested":1765754,"live":117,"allPrime":[],"adj":[],"maxReject":250109,"small":[]}],[8,{"w":"64272427242","classes":244800,"tested":3783801,"live":248,"allPrime":[],"adj":[],"maxReject":264827,"small":[]}],[8,{"w":"64272427246","classes":269280,"tested":4162170,"live":241,"allPrime":[[4771759919,[]]],"adj":[4771759919],"maxReject":300163,"small":[[59,[2,8,14,30,44,48,78,90]]]}]];
if(JSON.stringify(result)!==JSON.stringify(expectedResult))throw Error("certificate mismatch");
console.log(JSON.stringify(result,null,2));
```

All primality decisions are exact. This gives a finite sharp staircase step; it does not establish the unbounded ceiling or the Gilbreath leading-wall conjecture.
