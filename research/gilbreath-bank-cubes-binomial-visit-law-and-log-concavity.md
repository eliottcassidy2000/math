# A binomial law inside the three Gilbreath read-bank cubes

The [diameter census](https://github.com/eliottcassidy2000/math/blob/16d294cc314aa8cfd79e31a832666ae7908d8487/research/heraclitus-gilbreath-diameter-shortest-schedule-visit-distribution.md) counts visits to size 17 on shortest routes. For any pair of optimum banks **in the same one of the three four-cubes**, there is an exact closed form. If they differ in d independent swaps, d≥1, the visit polynomial is

    d! (1+2z)^(d−1).

In particular opposite corners have 648 shortest routes: 24, 144, 288 and 192 visiting capacity zero, one, two and three times. Across all 1,711 optimum pairs (including different components), the exact visit polynomials have **log-concave coefficients**: no interior gap, and a_j²≥a_(j−1)a_(j+1). This latter result is a finite census, not a general log-concavity theorem for reconfiguration graphs. The pooled total independently matches [88,768,051 shortest routes](https://github.com/eliottcassidy2000/math/blob/4dc53a1799660c33456544e838e94a0086ff9b70/research/erdos-gilbreath-all-shortest-route-buffer-spectrum.md).

The cube law has a repeated real root at −1/2, but general visit polynomials need not be real-rooted. After removing their lowest power of z, **848** of the 1,711 fail the stronger binomial-normalized Newton inequalities. One exact example is the pair with zero-based indices 0 and 13 in the replay's endpoint list: its nonzero coefficients are 8, 64, 180, 172. Newton would require 64²≥3·8·180, which fails. Ordinary log-concavity still holds.

## Why the cube formula is exact

Each component has a fixed 11-read core and four binary read pairs, with every one-of-each selection valid. A shortest route uses only the union of its endpoints, because it attains their Hamming distance. In the union of each entire cube, deleting both reads of any pair is invalid: the 7-wheel oracle finds a rival disjoint from the remaining bank. By monotonicity, a bank on a shortest path is therefore legal iff it retains the core and at least one read from every pair. This establishes that a changed pair must add its new read before dropping its old one; it is not enough to observe that the optimum graph is abstractly a hypercube.

Choose the order of the d additions (d! ways). The occupancy of open swaps is a walk from 0 to 0 through heights at most 2. Split at its returns to 0. An excursion starting d_i swaps has d_i−1 visits to height 2, since its only internal moves are cycles from 1 to 2 and back to 1. At each visit to 2 either of the two open swaps can close, and all downsteps from 1 are forced. Thus v visits mean d−v excursions. There are binom(d−1,v) ordered compositions of the start count into that many excursions, and 2^v choices of which open swap closes. This proves the formula. The same argument applies to other read banks only after the no-missing-pair condition has been certified.

## Replay

The code uses the earlier census list and exact four-gap prefix oracle. The prefilter starts with archived mismatch sets; each later failing oracle call supplies another actual rival mask, so no projected test can wrongly certify a bank. At size 15 the full optimum list is sufficient. At size 17 validity follows from the preceding legal addition. Coefficient comparisons are exact; even the unconstrained maximum number of schedules of an 18-step shortest path is 18!, below the integer precision limit. The log-concavity comparisons themselves use integers.

```js
function replay(){
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const links=[[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],14093],[[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],11341],[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],9689]];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), ab=Math.abs;
const val=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
const endpoints=[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,41,42],[2,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,7,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,7,10,12,14,18,19,23,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,41,42]];
const supports=[[42],[10],[3],[1,2],[8,12],[12,16],[16,18],[15,19],[14,18],[27,28,30],[31,37,41],[31,37,39],[34,36,37],[38,39,41],[1,4,7,9],[0,4,7,9],[0,7,8,9],[23,24,25,26],[25,26,29,30],[31,32,35,36],[1,6,16,23,24],[0,2,16,23,24],[18,21,22,33,34,40],[14,21,22,33,34,40],[4,6,9,11,16,23,24],[18,21,22,33,35,36,37],[21,22,23,25,26,38,39],[21,22,23,33,35,40,41],[25,26,27,28,33,34,40],[14,21,22,33,35,36,37],[24,26,27,28,29,33,35,36,37,39,41],[24,26,27,28,29,33,35,36,37,38,40],[2,4,6,11,13,14,16,23,25,35,36,37],[0,1,6,8,11,13,14,16,23,25,35,36,37],[2,4,6,11,13,14,16,17,20,21,22,23,25],[0,1,6,8,11,13,14,16,17,20,21,22,23,25],[2,4,6,11,13,14,16,22,24,25,26,27,28,29],[0,1,6,8,11,13,14,16,22,24,25,26,27,28,29]];
const marks=Array.from({length:43},(_,i)=>1n<<BigInt(i)),
      mask=a=>a.reduce((r,i)=>r|marks[i],0n);
const F=endpoints.map(mask), E=supports.map(mask), cache=new Map();
const pop=a=>{let n=0;for(;a;a&=a-1n)n++;return n;};
for(const f of F){
  cache.set(f,true);
  for(const b of marks)if(!(f&b))cache.set(f|b,true);
}
const diff=D, G=O.slice(1).map((x,i)=>(x-O[i])/2), bit=i=>1n<<BigInt(i);
const T=new Uint8Array(6**4);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++)
 T[216*a+36*b+6*c+d]=diff(diff(diff([a,b,c,d])))[0];
const order=G.map(a=>[a,...[1,2,3,4,5].filter(b=>b!==a)]);
function rival(m){
 const pin=W.map((_,i)=>(m&bit(i))!==0n), g=[];
 let mismatch=0n;
 function go(s,m3,m5,m7,changed){
  const L=g.length;
  if(L===46){
   if(!changed)return false;
   for(let i=0;i<W.length;i++)if(T[216*g[i]+36*g[i+1]+6*g[i+2]+g[i+3]]!==W[i])
    mismatch|=bit(i);
   return mismatch!==0n;
  }
  const h=L<3?0:216*g[L-3]+36*g[L-2]+6*g[L-1];
  for(const a of order[L]){
   if(L>=3&&pin[L-3]&&T[h+a]!==W[L-3])continue;
   const y=s+2*a,u=m3|(1<<(y%3)),v=m5|(1<<(y%5)),w=m7|(1<<(y%7));
   if(u===7||v===31||w===127)continue;
   g.push(a);if(go(y,u,v,w,changed||a!==G[L]))return true;g.pop();
  }
  return false;
 }
 go(0,1,1,1,false);return mismatch;
}


function good(x){
  if(cache.has(x))return cache.get(x);
  let result=false;
  if(E.every(e=>e&x)){
    {const ry=rival(x);result=!ry;if(ry)E.push(ry);}
  }
  cache.set(x,result);
  return result;
}
const comp=new Int8Array(F.length).fill(-1),groups=[];
for(let i=0;i<F.length;i++)if(comp[i]<0){const L=[i],j=groups.length;comp[i]=j;for(let a of L)for(let b=0;b<F.length;b++)if(comp[b]<0&&pop(F[a]^F[b])===2){comp[b]=j;L.push(b);}groups.push(L);}
let hard=-1, center=groups.findIndex(g=>g.length===11);
function dist(G,H){return Math.min(...G.flatMap(i=>H.map(j=>pop(F[i]&~F[j]))));}
for(let i=0;i<groups.length;i++)if(dist(groups[i],groups[center])===3)hard=i;
let nNewtonFail=0;const V=new Map(),totals=new Map(),by={},holes=[],nonlog=[],examples={},cube={yes:0,no:0};
const fact=d=>{let v=1;for(let i=2;i<=d;i++)v*=i;return v};
const choose=(n,k)=>{let v=1;for(let j=0;j<k;j++)v=v*(n-j)/(j+1);return v};
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
 const A=F[i],B=F[j],d=pop(A&~B);
 V.clear();
 function solve(s,n){
  if(s===B)return [1];
  if(V.has(s))return V.get(s);
  const ans=Array(d).fill(0);
  function add(v,h){for(let k=0;k<v.length&&k+h<d;k++)ans[k+h]+=v[k]||0;}
  if(n>15)for(let z=s&~B;z;z&=z-1n){const q=s^(z&-z);if(n===16?!F.includes(q):!good(q))continue;add(solve(q,n-1),0);}
  if(n<17)for(let z=B&~s;z;z&=z-1n)add(solve(s|(z&-z),n+1),+(n===16));
  V.set(s,ans);return ans;
 }
 const R=solve(A,15),lo=R.findIndex(x=>x),hi=R.findLastIndex(x=>x);
 if(lo<0)throw Error("no route");
 for(let k=lo+1;k<hi;k++){const u=k-lo,d=hi-lo;
 if(BigInt(R[k])**2n*BigInt(u*(d-u))<BigInt(R[k-1])*BigInt(R[k+1])*BigInt((u+1)*(d-u+1))){nNewtonFail++;break;}
} const key=lo+","+hi;(by[d]??={})[key]=((by[d]??={})[key]??0)+1;
 if(!totals.has(d))totals.set(d,Array(d).fill(0));R.forEach((x,i)=>totals.get(d)[i]+=x);
 if(R.slice(lo,hi+1).includes(0))holes.push([i,j,R]);
 if(R.some((a,k)=>k>lo&&k<hi&&BigInt(a)**2n<BigInt(R[k-1])*BigInt(R[k+1])))nonlog.push([i,j,R]);
 if(comp[i]===comp[j]&&groups[comp[i]].length===16){let v=R.every((x,k)=>x===fact(d)*choose(d-1,k)*2**k);cube[v?"yes":"no"]++;if(!v&&!examples[d])examples[d]=[i,j,R];}
}
const total=[...totals.values()].flat().reduce((a,b)=>a+b,0);
if(nNewtonFail!==848||holes.length||nonlog.length||cube.yes!==360||cube.no||total!==88768051)throw Error("census");
for(const G of groups.filter(g=>g.length===16)){
 let u=0n,c=(1n<<43n)-1n;for(const i of G){u|=F[i];c&=F[i];}
 const V=marks.flatMap((t,i)=>((u^c)&t)?[i]:[]);if(pop(c)!==11||V.length!==8)throw Error("cube shape");
 const signatures=V.map(j=>G.reduce((v,i,k)=>v|((F[i]&marks[j])?1<<k:0),0));
 for(let i=0;i<V.length;i++){
  const j=signatures.indexOf(signatures[i]^65535);
  if(j<0||!rival(u^marks[V[i]]^marks[V[j]]))throw Error("missing-pair certificate");
 }
}
return {total,by,totals:[...totals],holes:holes.slice(0,7),nHoles:holes.length,nonlog:nonlog.slice(0,7),nNonlog:nonlog.length,cube,examples,cache:cache.size};
}
console.log(replay());
```

These are routes between finite wheel certificates. They make no claim about actual consecutive-prime tapes.
