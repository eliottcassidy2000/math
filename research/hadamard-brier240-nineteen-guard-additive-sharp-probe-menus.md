# Sharp fixed probe menus for additive prime powers in the 19-guard closure

The [11,520-class additive exclusion](https://github.com/eliottcassidy2000/math/blob/0990da199b94c67fd653e3ec405593359ef326a3/research/hadamard-brier240-nineteen-guard-full-sign-lock-no-additive-powers.md) and [uniform final-pair test](https://github.com/eliottcassidy2000/math/blob/2630f9f8b858caa52b95581bca7c86031b3bfa4f/research/gauss-brier19-additive-uniform-probe-pair-census.md) permit a much smaller *fixed* proof menu. First determine the possible base q using the ordinary full covering bank. For a singly covered phase, then permit only membership tests and pairwise exponent comparisons from a fixed menu among the sixteen existing guards at most 1321. The sharp tradeoff (menu size, largest probe) is

| Size | Largest probe | Example |
| ---: | ---: | --- |
| 6 | 41 | 3, 7, 11, 13, 31, 41 |
| 5 | 61 | 7, 11, 31, 41, 61 |
| 4 | 241 | 13, 97, 151, 241 |

The six-probe bank at ceiling 41 is unique; at ceiling 61 there are three five-probe optima. No triple works. There are 39 four-probe banks across the full menu, of which exactly two attain ceiling 241 (replace 13 by 17 for the other). This is about secondary proof probes, **not** discarding the nineteen primary divisibility guards.

For each singly covered phase, record S, the set of probes that already exclude the hypothesized power, and B, the list of pairs with incompatible required exponents. A fixed menu K excludes the case exactly when K∩S is nonempty or K contains a pair in B. Deduplicating these small clauses gives **141,846 patterns**. The replay exhausts all nonempty subsets of the sixteen-prime menu. A sum can only equal a positive power; an absolute difference is checked in both signs. Running the stronger test with both signs also for the sum gives the same 141,846 patterns and 39 four-probe menus.

## Exact replay (Node.js)

```js
const out=(()=>{

const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],N=240;
const p=[257,97,673,4278255361,394783681,46908728641],D=[16,48,48,80,240,240];

const old19=old.filter(q=>q[0]!==61681), base=[];
for(const [r,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])for(let i=3;i<6;i++)for(let j=3;j<6;j++)if(i!==j)
base.push(old19.concat([[p[0],D[0],r,(r+8)%16],[p[1],D[1],u,(u+24)%48],[p[2],D[2],v,(v+24)%48],[p[i],D[i],(78+D[i]/2)%D[i],78%D[i]],[p[j],D[j],(198+D[j]/2)%D[j],198%D[j]]]));
function pow(a,b,p){let z=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;}
const sup=new Map();
for(const rows of base){
 const Q=rows.slice().sort((a,b)=>a[0]-b[0]),P=Q.map(x=>x[0]),key=P.join(),H=sup.get(key)??{P,C:new Map()};sup.set(key,H);
 const v=Q.map(([p,d,r,s])=>{const m=BigInt(p),x=Number(pow(2n,BigInt((d-(r??s))%d),m));return r===null?p-x:x;});
 for(let bits=0;bits<8;bits++)for(let invert=0;invert<2;invert++){
  const c=P.map((q,i)=>{let x=BigInt(bits>>([257,97,673].includes(q)?1:q>=394783681&&q!==4562284561?2:0)&1?q-v[i]:v[i]);const p=BigInt(q);return Number(invert?pow(x,p-2n,p):x);});
  for(let e=0;e<240;e++){const id=c.join();if(!H.C.has(id))H.C.set(id,c.slice());for(let i=0;i<c.length;i++)c[i]=(c[i]+(c[i]%2)*P[i])/2;}
 }
}
let res=[],patterns=new Map,pnames=null;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const mod=(a,p)=>{let z=a%p;return z<0?z+p:z;};
for(const {P,C} of sup.values()){
 const small=P.map((p,i)=>[p,i]).filter(([p])=>p<=1321), V=P.map(p=>{let r=1;return Array.from({length:240},()=>{const x=r;r=(r*2)%p;return x;});});
 pnames=small.map(x=>x[0]);
 const L=P.map(q=>small.map(([p,i])=>{if(q===p)return null;const reg=new Int16Array(p).fill(-1);let a=q%p,j=1;reg[1]=0;for(let y=a;y!==1;y=y*a%p)reg[y]=j++;return [p,i,reg,j];}));
 let one=0,two=0,fail=0,cl1=0,cl2=0,clFail=0,first=null,cells=0,probePairs=new Map;
 const G=L.map(X=>X.map(a=>X.map(b=>a&&b?gcd(a[3],b[3]):1)));
 const z=new Float64Array(P.length),a=new Int16Array(small.length),d=new Int16Array(small.length),P2=new Int32Array(small.length);
 for(const c of C.values()){
  let anyTwo=false,anyFail=false;
  for(const s of [-1,1])for(let n=0;n<240;n++){
   let own=-1;
   for(let i=0;i<P.length;i++){const v=c[i]+s*V[i][n], p=P[i];z[i]=v<0?v+p:v>=p?v-p:v;
     if(z[i]===0){if(own>=0){own=-2;break;}own=i;}}
   if(own===-2)continue;
   if(own===-1)throw Error("cover hole");
   cells++;
   for(const sign of (s===1?[1]:[-1,1])){

    let k=0,S=0,B=[];
    for(let ti=0;ti<L[own].length;ti++){const W=L[own][ti];if(!W)continue;
     const [p,i,R,o]=W,x=R[sign>0?z[i]:(z[i]===0?0:p-z[i])];
     if(x<0){S|=1<<ti;continue;}a[k]=x;P2[k]=ti;k++;
    }
    for(let i=0;i<k;i++)for(let j=0;j<i;j++)if((a[i]-a[j])%G[own][P2[i]][P2[j]])B.push((1<<P2[i])|(1<<P2[j]));
    if(!S&&!B.length)throw Error("unresolved");
    B.sort((a,b)=>a-b);const key=S+","+B.join(".");if(!patterns.has(key))patterns.set(key,{S,B});

   }
  }
  if(anyFail)clFail++;else if(anyTwo)cl2++;else cl1++;
 }
 res.push({P,classes:C.size,one,two,fail,cl1,cl2,clFail,cells,first,probePairs:[...probePairs]});
}

const Q=[...patterns.values()];Q.sort((a,b)=>pc(a.S)+a.B.length-pc(b.S)-b.B.length);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n}
let best=32,banks=[],upper=pnames.map(()=>({size:32,count:0,example:null}));
for(let K=1;K<(1<<pnames.length);K++){let n=pc(K),col=31-Math.clz32(K);if(n>best&&n>upper[col].size)continue;
 if(!Q.every(({S,B})=>(S&K)||B.some(x=>(K&x)===x)))continue;
 const b=pnames.filter((_,i)=>K>>i&1); if(n<upper[col].size)upper[col]={size:n,count:0,example:b};if(n===upper[col].size)upper[col].count++;if(n<best){best=n;banks=[]}if(n===best)banks.push(b);}
const ceiling=pnames.find((_,i)=>{const K=(1<<(i+1))-1;return Q.every(({S,B})=>(S&K)||B.some(x=>(K&x)===x));});return {patterns:Q.length,best,banks,ceiling,upper:upper.map((z,i)=>[pnames[i],z]).filter(x=>x[1].count)};

})();
if(out.patterns!==141846||out.best!==4||out.ceiling!==41||out.banks.length!==39||
   JSON.stringify(out.upper.slice(0,5).map(([p,x])=>[p,x.size,x.count]))!==JSON.stringify([[41,6,1],[61,5,3],[97,6,13],[151,5,17],[241,4,2]]))throw Error(JSON.stringify(out));
console.log(out);
```
