# Two-site rigidity excludes three more alternating-center tails for Rule 30

Under a hypothetically alternating center in the public singleton Rule 30 orbit, the eventual gap words **2, 4, and 14**, repeated indefinitely (in any phase), are impossible. This extends the [period-four ring argument for gap word 1](https://github.com/eliottcassidy2000/math/blob/d72ccad053c6dcd6cdd1fdfd42074677e11a79f9/research/rule30-alternating-center-period-four-ring-countermodel.md#the-same-gap-word-is-impossible-eventually-from-the-single-impulse). It does not exclude eventual alternation with other sample-gap words.

## A two-site proof

At each center-zero tick record site +1. For each proposed periodic gap word, build the phase graph on the two right-hand site bits. An edge consumes two Rule 30 updates with center inputs 0 and 1, branches only at the exterior input, and records the intermediate (center-one tick) value at site +1. The endpoint states must match the observed samples. Repeatedly delete any state with zero incoming or zero outgoing edges. An infinite forward path eventually lies in the final graph: induct on the number of deletion rounds, trimming one further initial edge each round (outgoing edges always exist in the surviving actual tail). The stable graph forces the odd-tick values completely, with these two-site certificates:
    
    gaps  2: observed 100      intermediate 110
    gaps  4: observed 10000    intermediate 11010
    gaps 14: observed 1010000  intermediate 1011010

Now both the center and site +1 are entirely periodic on a common tail. Write their bits c(t) and r(t). Rule 30 gives the left neighbor at time t as c(t+1) XOR (c(t) OR r(t)). This transports the same period left by arbitrary distance, without delaying the starting time T of the period relation. Taking the site at −(T+p) contradicts equality between times T and T+p: the first value is in vacuum and the second is the live leading edge. Hence none of these gap tails can occur. Only width two is needed once both predecessor and successor consistency are imposed. Merely tracking forward reachable phase banks takes more width for two of these words and still leaves an ambiguity on the third at width 24.

## Whole-line periodic spacetime census

For comparison, these three gap words do occur if the vacuum condition is dropped. For a configuration with a common temporal period p across the entire line, each column is a p-bit word. The same reverse rule acts deterministically on pairs of adjacent columns toward the left. Any bi-infinite orbit of that finite map lies on a directed cycle (each point has predecessors of arbitrary depth). To enumerate those with an alternating column, start only from the 2^p pairs with the first column 0101…; the opposite phase is a temporal shift of one of these. Identify cycles under spatial and temporal shift.

Exact primitive temporal periods at most 22 that support any alternating column are 4, 6, 10, 14. At each there is one configuration class up to these shifts. Their spatial periods are 7, 84, 155, 728 respectively, and the corresponding gap words are 1, 2, 4, 14 (cyclic order). In particular no three-zero gap is found anywhere at the sampled alternating columns of these four configurations. This census concerns whole-line time-periodic configurations, not a classification of individual periodic columns in arbitrary Rule 30 histories.

```js

function live(w,word){
 const N=2**w,H=N/2,M=N-1,b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),P=b.length;
 const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 let ok=b.map(t=>Uint8Array.from({length:N},(_,s)=>(s&1)===t?1:0)),r=0;
 function edges(s,j,prev,go) {for(let a=0;a<2;a++){let x=F(s,0,a);for(let e=0;e<2;e++){let q=F(x,1,e);if(prev?ok[(j+1)%P][q]:(q&1)===b[(j+1)%P])go(q,x&1);}}}
 for(;;){r++;let inD=b.map(()=>new Uint8Array(N)),outD=b.map(()=>new Uint8Array(N)),changed=0;
 for(let j=0;j<P;j++)for(let s=0;s<N;s++)if(ok[j][s])edges(s,j,true,q=>{outD[j][s]=1;inD[(j+1)%P][q]=1;});
 for(let j=0;j<P;j++)for(let s=0;s<N;s++)if(ok[j][s]&&(!inD[j][s]||!outD[j][s])){ok[j][s]=0;changed++;}
 if(!changed)break;}
 const mask=b.map((_,j)=>{let m=0;for(let s=0;s<N;s++)if(ok[j][s])edges(s,j,true,(_,t)=>{m|=1<<t;});return m;});
 return [r,mask,ok[0].reduce((a,b)=>a+b,0)];
}

for(const [w,m] of [["2","2,2,1"],["4","2,2,1,2,1"],["14","2,1,2,2,1,2,1"]])
 if(live(2,w)[1].join()!==m)throw Error("marked phase");

function fast(p) {
 const n=2**p,M=n-1,alt=M/3,rot=x=>(x>>>1)|((x&1)<<(p-1)),F=i=>{const a=Math.floor(i/n);return (rot(a)^(a|(i&M)))*n+a;};
 const V=new Set(),set=i=>V.add(i),has=i=>V.has(i);
 const O=[],T=new Set();
 for(let r=0;r<n;r++){
  const start=alt*n+r;if(has(start))continue;
  let i=start;while(!has(i)){set(i);T.add(i);i=F(i);}
 if(T.has(i)){let j=i,z=[];do{z.push(Math.floor(j/n));j=F(j);}while(j!==i);if(z.includes(alt)||z.includes(2*alt))O.push(z);} T.clear();
 }
 return {O,visited:V.size};
}

function canon(q){return q.map((_,i)=>q.slice(i).concat(q.slice(0,i)).join(",")).sort()[0];}
function report(p){
 const {O,visited}=fast(p),alt=(2**p-1)/3,R=new Map();
 for(const z of O){
  let d=p;for(let f=1;f<p;f++)if(p%f===0&&z.every(u=>(u&((1<<f)-1))*(((1<<p)-1)/((1<<f)-1))===u)){d=f;break;}
  const M=(1<<d)-1,C=z.map(u=>u&M);
  const key=Array.from({length:d},(_,i)=>canon(C.map(u=>((u>>i)|(u<<(d-i)))&M))).sort()[0];
  if(!R.has(key)){const A=new Set();for(let i=0;i<z.length;i++)if(z[i]===alt||z[i]===2*alt){
   const v=z[(i+z.length-1)%z.length];let s="";for(let j=0;j<d;j++)if((z[i]>>j&1)===0)s+=v>>j&1;
   s=s.slice(s.indexOf("1"))+s.slice(0,s.indexOf("1"));const hits=[...s].flatMap((t,j)=>t==="1"?[j]:[]);
   const g=hits.map((t,j)=>(hits[(j+1)%hits.length]+s.length-t-1)%s.length);
   A.add(canon(g));}
   R.set(key,[d,z.length,[...A].sort()]);
  }
 }
 return [p, visited, O.length,[...R.values()].sort((a,b)=>a[0]-b[0])];
}

const r=Array.from({length:11},(_,i)=>report(2*i+2));
if(JSON.stringify(r)!=="[[2,7,0,[]],[4,31,2,[[4,7,[\"1\"]]]],[6,151,1,[[6,84,[\"2\"]]]],[8,437,4,[[4,7,[\"1\"]]]],[10,1592,1,[[10,155,[\"4\"]]]],[12,6649,3,[[4,7,[\"1\"]],[6,84,[\"2\"]]]],[14,23779,2,[[14,728,[\"1,4\"]]]],[16,90541,4,[[4,7,[\"1\"]]]],[18,336517,1,[[6,84,[\"2\"]]]],[20,1265081,4,[[4,7,[\"1\"]],[10,155,[\"4\"]]]],[22,4811759,0,[]]]")throw Error("period census");
```
