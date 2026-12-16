# A missing report makes six initial flags necessary for optimal two-batch feedback

The [mixed-fault frontier](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md) prices four true bucket losses, two wrong replies, and one located missing reply. Both 561-prime profiles can attain their unrestricted minimum of **12 queries in two batches**. Their shortest openings differ sharply:

| Profile, named by the no-erasure adaptive cost | Shortest optimal split | Grouped optimal openings |
|---|---:|---:|
| 10 reads without report erasure | 9+3 | 1 |
| 9 reads without report erasure | 6+6 | 12 |

On the better opening, ask for all three site-70 and all three site-64 guards in parallel. Every optimal two-batch opening contains those six physical guards; there are 1,3,4,3,1 grouped choices at initial sizes 6 through 10. The other profile's unique opening is the site-70 and site-64 triples plus the group consisting of prime 11, prime 31 and the site-13 guard. Compare the [no-erasure census](https://github.com/eliottcassidy2000/math/blob/622cee7f2c104a8336857b61d84dce06bfe6e02c/research/gilbreath-shift-fifteen-561-reserve-two-batch-optimal.md), where three initial reads suffice for both.

## Fixed-tail test

Use the five dangerous four-loss worlds from the pinned frontier. The replay verifies the [pair-conflict property](https://github.com/eliottcassidy2000/math/blob/39eabe432499df57f5a983f114b95f57f3ec1af5/research/weil-gilbreath-four-class-flags-pair-obstructions-and-six-bank-factorization.md): any set of worlds collectively killing all four classes already contains a conflicting pair. If the first batch costs worlds i and j respectively d_i and d_j lies, and e report erasures remain, the tail must distinguish that pair on at least 5+e−d_i−d_j coordinates whenever both remain viable. This is necessary and sufficient: erase up to e differences and split the rest between the two remaining lie allowances. The tail must meet all live pair inequalities simultaneously. The two-batch replay enumerates initial multiplicities and totals of observed ones and erased coordinates on each truth type. It consumes erased reads without charging a lie, and never reads the same physical slot twice. This prices the four named completions, not primality or arbitrary covers.

```js
function run(r){
 const A=r.groups.map(g=>g.length), W=r.groups.map(([q])=>r.worlds.map(x=>Number(x.includes(q))));
 const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if((r.fail[i]|r.fail[j])===15)pairs.push([i,j]);
 const P=pairs.map(([i,j])=>W.map(R=>R[i]^R[j]));
 for(let b=1;b<32;b++)if(r.fail.reduce((s,m,i)=>b>>i&1?s|m:s,0)===15&&!pairs.some(([i,j])=>(b>>i&1)&&(b>>j&1)))throw Error("not pairwise");
 function comb(V,d,cb,i=0,B=[]){
  if(i===V.length)return d===0&&cb(B);
  const min=Math.max(0,d-V.slice(i+1).reduce((a,b)=>a+b,0));
  for(let j=min;j<=Math.min(V[i],d);j++){B.push(j);const x=comb(V,d-j,cb,i+1,B);B.pop();if(x)return x;}
  return false;
 }
 const memo=new Map();
 function tail(D,V,b,E){
  const need=pairs.map(([i,j])=>D[i]>2||D[j]>2?0:5+E-D[i]-D[j]);
  if(need.every(x=>!x))return [];
  if(need.some((n,i)=>n>P[i].reduce((s,x,j)=>s+V[j]*x,0)||n>b))return null;
  const k=[need.join(''),V.join(''),b].join('/');
  if(!memo.has(k))memo.set(k,comb(V,b,B=>P.every((R,i)=>R.reduce((s,x,j)=>s+x*B[j],0)>=need[i])?B.slice():false)||null);
  return memo.get(k);
 }
 function first(B,d, save=false){
  const b=d-B.reduce((s,t)=>s+t,0), V=A.map((a,j)=>a-B[j]), trials=new Map();
  function go(i,D,E){
   if(pairs.every(([a,b])=>D[a]>2||D[b]>2))return true;
   if(i===B.length){const y=tail(D,V,b,E);if(y===null)return false;if(save)trials.set(D.join('')+E,y);return true;}
   for(let e=0;e<=Math.min(E,B[i]);e++)for(let h=0;h<=B[i]-e;h++){
    const C=D.map((x,j)=>Math.min(3,x+(W[i][j]?B[i]-e-h:h)));
    if(!go(i+1,C,E-e))return false;
   }return true;
  }
  const ok=go(0,[0,0,0,0,0],1);return ok?{B:B.slice(),trials:[...trials]}:null;
 }
 let D=12,all=[];for(;D<=16;D++){
  for(let d=1;d<=D;d++)comb(A,d,B=>{const y=first(B,D,true);if(y)all.push(y);return false;});
  if(all.length)break;
 }
 const hist={};for(const {B} of all){const n=B.reduce((s,x)=>s+x,0);hist[n]=(hist[n]??0)+1;}
 return {D,hist,mandatory:A.map((_,i)=>Math.min(...all.map(x=>x.B[i]))),n:all.length,first:all[0],pairs};
}
const Z=[{"groups":[[5,17,10900,10901],[11,31,10000],[10500,10501,10502],[10400,10401,10402],[41,10200,10201],[3]],"worlds":[[3,11,31,10000],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[7,3,5,14,12]},{"groups":[[10500,10501,10502],[17,10900,10901],[10400,10401,10402],[41,10200,10201],[11,10300],[3],[5]],"worlds":[[3,5,11,10300],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[13,3,5,14,12]}].map(run);
if(Z.map(x=>[x.D,x.n,x.mandatory.join('')].join('/')).join(';')!=='12/1/033300;12/12/3030000')throw Error('opening census');
if(JSON.stringify(Z.map(z=>z.hist))!==JSON.stringify([{9:1},{6:1,7:3,8:4,9:3,10:1}]))throw Error('opening sizes');

```
