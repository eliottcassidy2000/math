# Exact rank-free local witness budgets: 34 and 44

Keep [Littlewood's posted sparse chains, marked jumps, and wheel through 31](./littlewood-gilbreath-rank-free-sharp-caps67-and66.md) intact. A named arithmetic action is either one proper-divisor check at a composite endpoint or one primality check at a prime strictly inside a proposed gap. Given this observation model, the exact numbers of extra actions are **34** for cap 67 at depth 10 and **44** for cap 66 at depth 11, including the checks needed for all prior caps in the corresponding proofs. The posted banks used 37 and 49 actions. The improvement requires no indexed gap or parity tape and does not extend the certified depth.

| depth | chain jumps unchanged | surviving placed bad words before extras | useful site actions | reduced demands | exact named actions | selected primes |
|---:|---:|---:|---:|---:|---:|---:|
|10|132,273|17,507|545|563|34|6|
|11|133,785|173,734|793|2,464|44|8|

As a separate check, restricting the menu to only the already published sites gives minima 34 and 45 respectively; the 44-action depth-11 bank uses genuinely new choices. The minima keep the chain and modular wheel fixed and charge every extra action at its named site. They do not price a global divisibility screen, a different cap chain, or alternative proof systems.

## Exact obstruction cover

Take away all extra actions and replay the hot-ancestor growth with the fixed chain only. Record every surviving positioned bad word, not just every unpositioned template. Prior sharp caps are enforced at every proper cone because the final bank proves them inductively. A genuine failure at a given depth must appear: follow a hot parent down to the raw exceptional gap and grow back to the full word. It is excluded by the chain if an already named prime lies strictly inside one of its gaps, and by the wheel if a named endpoint is a forbidden residue.

For each surviving word, list **every** composite among its proposed prime endpoints and **every** actual prime strictly inside one of its proposed gaps. Generation can use a full sieve to find candidate sites, but verification uses the selected arithmetic observations. A composite site's possible proper divisors are equivalent in this cost model; keep one. These are all useful actions, since a site outside those positions cannot exclude that word. Each word gives a hitting constraint on actions. Drop duplicate or superset constraints. Drop an action only if another action covers all its remaining constraints, then take forced single options. In the residual action/constraint incidence graph distinct components are independent. The exact recurrence chooses an uncovered constraint, branches over its surviving actions, and memoizes the remaining constraint mask. Any possible bank must take one of those actions. This proves optimality within the named-observation model and returns explicit divisors and prime values.

At depth 11, eliminating dominated actions leaves 195, and after forced actions the largest residual component has 1,244 constraint nodes but costs just four actions. That component uses 14,914 memoized subsets. The continuum distinction is the same as in the [fresh seam cover](./nemenyi-gilbreath-peak-fresh-boolean-rank-2289.md): separate the small forced obligations from optional overlaps before exact search. Here the covered objects are possible failing arithmetic cones, not accepted words.

## Replay

Set FIXTURE to 1 or 2. The script outputs the minimum and the selected checked site list; d=0 indicates the primality of x, otherwise d is a proper divisor of x. It verifies coverage on every enumerated bad word.

```js
const FIXTURE=2; // 1 for depth 10, 2 for depth 11
const DATA=[{"B":71,"D":6,"marks":[[2010733,2010881],[4652353,4652507],[6034247,6034393],[7230331,7230479],[8421251,8421403],[11113933,11114087],[11981443,11981587],[13626257,13626407],[15203977,15204131]],"chain":125708,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543]]},{"B":68,"D":10,"marks":[[2010733,2010881],[3826019,3826157],[4652353,4652507],[6034247,6034393],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8421251,8421403],[8917523,8917663],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11113933,11114087],[11501881,11502019],[11981443,11981587],[13626257,13626407],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14518211,14518351],[15203977,15204131]],"chain":132273,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[2010719,131],[15204139,103],[8421509,0],[13626241,61],[7230313,53],[4652581,0],[13626409,2003],[2010907,97],[6034421,41],[8421221,107],[15204143,1951],[8421401,401],[11114189,0],[6034423,163],[4652617,0],[4652591,1217],[4652327,59],[8421451,1259],[2010707,47],[11114167,43],[4652597,1667],[4652539,983],[4652563,59],[4652621,557],[11114177,73]]},{"B":67,"D":11,"marks":[[2010733,2010881],[3826019,3826157],[4652353,4652507],[6034247,6034393],[6371401,6371537],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8421251,8421403],[8917523,8917663],[9286663,9286799],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11113933,11114087],[11501881,11502019],[11521051,11521187],[11981443,11981587],[12475513,12475649],[13626257,13626407],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14518211,14518351],[15203977,15204131]],"chain":133785,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[15204139,103],[8421509,0],[13626241,61],[2010719,131],[7230313,53],[4652581,0],[2010907,97],[8421221,107],[13626409,2003],[15204143,1951],[8421401,401],[11114189,0],[6034421,41],[4652617,0],[4652591,1217],[4652327,59],[8421451,1259],[11114167,43],[6034423,163],[4652597,1667],[2010623,1259],[4652539,983],[4652563,59],[4652621,557],[11114177,73],[8421437,733],[11114119,389],[2010917,941],[8421449,109],[8421139,457],[15203861,0],[11113913,0],[13626427,881],[7230143,71],[2010643,1409],[4652651,193],[11114153,53]]}];
const SHARP=[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617,4652623,4652677,4652689,4652699,4652719,4652723,4652737];

const N=16290089,bad=new Uint8Array(N+1),p=[];
for(let d=3;d*d<=N;d+=2)if(!bad[d])for(let x=d*d;x<=N;x+=d+d)bad[x]=1;
for(let d=3;d<=N;d+=2)if(!bad[d])p.push(d);
const prime=x=>x>=3&&x<=N&&(x&1)&&!bad[x];
const C=[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62];
const Q=[3,5,7,11,13,17,19,23,29,31];
const unit=x=>Q.every(q=>x===q||x%q!==0);
function fold(v,t){
 const a=Int16Array.from({length:v.length-1},(_,i)=>(v[i+1]-v[i])/2);
 if(a.some(x=>x<1||x>77))return -1;
 for(let r=1;r<a.length;r++)for(let i=0;i<a.length-r;i++){
  a[i]=Math.abs(a[i]-a[i+1]);if(r<t&&a[i]>C[r])return -1;
 }
 return a[0];
}
function prep(F){
 const {B,D,marks,tests}=F,short=2*B,chain=[3],composite=new Set(),extraPrime=new Set();
 for(const [x,d] of tests){
  if(d){if(d<=1||d>=x||x%d)throw Error("factor");composite.add(x);}
  else{if(!prime(x))throw Error("extra prime");extraPrime.add(x);}
 }
 // Generate a suitable chain. The verifier uses only the primality and
 // jump lengths of the emitted chain, not how it was selected.
 let j=0;
 for(const [a,b] of [...marks,[N,N]]){
  if(a<p[j]||!prime(a)||!prime(b)||b<a||b-a>154)throw Error("mark");
  while(p[j]<a){let k=j+1;while(p[k]<=a&&p[k]-p[j]<=short)k++;
   if(--k===j||!prime(p[k])||p[k]-p[j]>short)throw Error("chain");
   chain.push(p[k]);j=k;
  }
  if(a!==b){while(p[j]<b)j++;if(p[j]!==b)throw Error("anchor");chain.push(b);}
 }
 if(chain.length-1!==F.chain)throw Error("chain length");
 const known=chain;
 const floor=new Int32Array(N+1);
 for(let x=0,i=0;x<=N;x++){if(known[i]===x)i++;floor[x]=i;}
 const past=(a,b)=>floor[b-1]!==floor[a];
 const out=[];for(let t=1;t<=D;t++){
  const want=C[t]+1;if(want<B)throw Error("no large raw anchor");
  let S=new Map();
  const add=(A,x)=>{if(fold(x,t)>=want)A.set(x.join(),x);};
  for(const [a,b] of marks)for(let u=a;u+2*(B+1)<=b;u+=2)if(unit(u))
   for(let v=u+2*(B+1);v<=b;v+=2)if(unit(v)&&!past(u,v))add(S,[u,v]);
  for(let len=1;len<=t;len++){
   const A=new Map();
   for(const x of S.values()){
    const l=x[0],r=x.at(-1);
    for(let y=l-2;y>=Math.max(3,l-154);y-=2){if(past(y,l))break;if(unit(y))add(A,[y,...x]);}
    for(let y=r+2;y<=Math.min(N,r+154);y+=2){if(past(r,y))break;if(unit(y))add(A,[...x,y]);}
   }
   S=A;
  }
  out.push([...S.values()]);
 }
 return out;
}
const f=DATA[FIXTURE],all=prep(f).flat(), menu=[], ids=new Map,br=[];
function action(x,type){const key=x+','+type;if(!ids.has(key)){ids.set(key,menu.length);menu.push([x,type]);}return 1n<<BigInt(ids.get(key));}
function hb(x){let l=0,h=p.length;while(l<h){const m=(l+h)>>>1;if(p[m]<=x)l=m+1;else h=m;}return l;}
for(const w of all){
 let z=0n;const W=new Set(w);for(const x of w)if(!prime(x))z|=action(x,1);
 let i=hb(w[0]);while(p[i]<w.at(-1)){if(!W.has(p[i]))z|=action(p[i],0);i++;}
 if(!z)throw Error("bad fixture");br.push(z);
}
const bit=function*(x){while(x){const b=x&-x;yield b.toString(2).length-1;x^=b;}};
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const M=[...new Set(br)].map(x=>[x,pop(x)]).sort((a,b)=>a[1]-b[1]),A=[];
for(const [m] of M)if(!A.some(x=>(x&m)===x))A.push(m);

const project=[];
for(let i=0;i<menu.length;i++){
 let b=0n;for(let j=0;j<A.length;j++)if(A[j]&(1n<<BigInt(i)))b|=1n<<BigInt(j);
 if(b)project.push([i,b,pop(b)]);
}
project.sort((a,b)=>b[2]-a[2]);
const opts=[];
for(const x of project)if(!opts.some(y=>(x[1]&y[1])===x[1]))opts.push(x);
const F=A.map((_,j)=>opts.filter(y=>y[1]&(1n<<BigInt(j))));
const countStats=[];
function fmin(A){
 let U=(1n<<BigInt(A.length))-1n, list=[];
 const forced=[...new Map(F.filter(a=>a.length===1).map(a=>[a[0][0],a[0]])).values()];
 for(const [i,b] of forced){list.push(i);U&=~b;}
 while(U){
   let V=U&-U,front=V;const seen=new Set;
   while(front){let grow=0n;for(const i of bit(front))for(const x of F[i])if(!seen.has(x[0])){seen.add(x[0]);grow|=x[1];}
     front=grow&U&~V;V|=front;}
   U&=~V;
   const memo=new Map([[0n,[]]]);
   function search(V){
     if(memo.has(V))return memo.get(V);let o=null;
     for(const i of bit(V))if(!o||F[i].length<o.length)o=F[i];
     let best=null;
     for(const [i,b] of o){const z=[i,...search(V&~b)];if(!best||z.length<best.length)best=z;}
     memo.set(V,best);if(memo.size>120000)throw Error("guard "+pop(V));return best;
   }
   const v=search(V);list.push(...v);countStats.push([pop(V),v.length,memo.size]);
 }
 return list;
}
const output=fmin(A).map(i=>{const [x,y]=menu[i];let d=0;if(y){for(let q=3;q*q<=x;q+=2)if(x%q===0){d=q;break;}if(!d)throw Error("divisor");}return [x,d];});
if(all.some(w=>!output.some(([x,d])=>d?w.includes(x):(w[0]<x&&x<w.at(-1)&&!w.includes(x)))))throw Error("coverage");
if(output.length!==({1:34,2:44})[FIXTURE])throw Error("count");
return {bad:all.length,possible:menu.length,min:output.length,A:A.length,atoms:A.filter(x=>pop(x)===1).length,stats:countStats,undominated:opts.length,output};

```
