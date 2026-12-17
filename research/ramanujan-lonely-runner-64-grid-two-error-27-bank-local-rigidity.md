# The 27-read physical bank cannot be shortened by three local exchanges

The [known universal 27-read bank](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md) cannot be converted to a distance-five 26-bank by deleting at most three rows and adding the requisite number of new physical rows. This only excludes banks sharing at least 24 actual rows with that particular bank; 26 remains open. The failure already holds over F2, and allowing physical reads of arbitrarily high degree does not change it.

## One- and two-row deletion

Every nonzero input needs at least five nonzero counts modulo 2. After deleting two rows, if a word has remaining weight ≤3, no one additional row can fix it. Among the 351 pairs, 291 fail for that reason. The other 60 give a set of weight-four witnesses, each demanding dot product one on the new row; in all 60 cases the resulting affine system is inconsistent. This even permits an arbitrary binary linear replacement, not necessarily a physical row. A bank obtained by deleting a single row would also be obtainable by deleting two and adding one of those rows back, so it is excluded as well.

## Three deleted rows

Of the 2925 triples, 480 leave a word of weight ≤2. Of the rest, 2367 fail even if the two replacements can be arbitrary binary linear rows. Exactly 78 triples can be repaired with two such abstract rows, but **none** can be repaired with physical rows. All potential physical rows occur in the intersection closure of the 32 single-guard masks (the all-ones row is the empty intersection), which contains 354 rows including the zero row. This is also the count through degree three, as comparison with singleton/pair/triple enumeration shows. Once both new rows are required to hit every residual weight-three word, 218 deletion triples already have no candidate even for one new physical row. For the other 2227, no pair covers every residual weight-four word. Repeated candidate rows were allowed in the rejection search, which only strengthens it.

The distinction is a finite analogue of [physical probe versus encoded signature](https://github.com/eliottcassidy2000/math/blob/7041e14071dba5f733da3d323ff5a248ae57127f/research/lonely-runner-four-coset-seam-physical-probe-budgets.md). The next serious test is either to change at least four of the named reads in the known 27-bank or to build a 26-bank directly from a binary code and verify every integer erasure inverse. No binary result here establishes that second step.

## Exact replay
```js
const L=[[3,7],[13,27],[19,29],[1,7,15],[21,27,31],[13,21],[3,19,21],[9,11,17],[5,9,31],[7,9,29],[17,21,25]];

const B=[[],[1,3,5],[5],[1,5],[25],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const row=g=>Array.from({length:16},(_,i)=>Number(g.every(u=>{const r=u*(2*i+1)%64;return r>16&&r<48;})));

function subsets(n,k,i=0){if(k===0)return [[]];return Array.from({length:Math.max(0,n-i-k+1)},(_,j)=>j+i).flatMap(v=>subsets(n,k-1,v+1).map(a=>[v,...a]));}
const pars=x=>{x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const bin=r=>r.reduce((s,x,i)=>s|((x&1)<<i),0);
const old=[...B,...L].map(g=>bin(row(g))), words=[];
for(let x=1;x<65536;x++){let w=0;for(let i=0;i<old.length;i++)w|=pars(old[i]&x)<<i;let d=pop(w);if(d<=7)words.push([x,w,d]);}
const add=(basis,x,r)=>{let y=x|(r<<16);for(let i=15;i>=0;i--)if(y>>i&1){if(!basis[i]){basis[i]=y;return true;}y^=basis[i];}return y===0;};
const single=Array.from({length:32},(_,i)=>[2*i+1]);let maskBank=new Map([[65535,[]]]);
for(const g of single)for(const [r,w] of [...maskBank]){let z=r&bin(row(g));if(!maskBank.has(z))maskBank.set(z,w.concat(g));}
let stats={a:0,b:0,c:0,d:0,e:0}, minMid=1e9, hits=[];
for(const inds of subsets(27,3)){
 const dm=inds.reduce((r,i)=>r|1<<i,0),low=[],mid=[];let bad=false;
 for(const [x,w,d] of words){const k=d-pop(w&dm);if(k<3){bad=true;break;}if(k===3)low.push(x);if(k===4)mid.push(x);}
 if(bad){stats.a++;continue;}
 let W=[];if(low.some(x=>!add(W,x,1))){stats.b++;continue;}
 let P=[...maskBank.keys()].filter(r=>low.every(t=>pars(r&t)));if(!P.length){stats.c++;continue;}
 let bound=mid.length;for(const a of P){let miss=mid.filter(t=>!pars(a&t));bound=Math.min(bound,miss.length);for(const b of P)if(miss.every(t=>pars(b&t))){hits.push([inds,maskBank.get(a),maskBank.get(b)]);}}
 minMid=Math.min(minMid,bound);stats.d++;
}if(maskBank.size!==354||stats.a!==480||stats.b!==0||stats.c!==218||stats.d!==2227||hits.length)throw Error("physical radius");
const cubic=new Set([65535]);for(let k=1;k<=3;k++)for(const I of subsets(32,k))cubic.add(bin(row(I.map(i=>2*i+1))));
if(cubic.size!==maskBank.size)throw Error("cubic closure");
let stats2=[0,0,0],stats3=[0,0,0,0],surv=[],maxDim=0,examples=[];
for(let t=2;t<=3;t++)for(const inds of subsets(27,t)){
 const mask=inds.reduce((r,i)=>r|1<<i,0),low=[],mid=[];let bad=false;
 for(const [x,w,d] of words){const k=d-pop(w&mask);if(k<5-(t-1)){bad=true;break;}if(k===5-(t-1))low.push(x);if(k===4)mid.push(x);}
 let stats=t===2?stats2:stats3;
 if(bad){stats[0]++;continue;}
 let W=[];if(low.some(x=>!add(W,x,1))){stats[1]++;continue;}
 if(t===2){stats[2]++;continue;}
 let dim=16-W.filter(Boolean).length;maxDim=Math.max(dim,maxDim);
 let found=false,tested=0;
 function dfs(i,a){if(found)return;if(i===16){
  tested++;
  const C=W.slice();for(const x of mid)if(!pars(x&a)&&!add(C,x,1))return;
  found=true;return;}
  if(W[i])dfs(i+1,a|((W[i]>>16&1)^pars(W[i]&a))<<i);
  else{dfs(i+1,a);dfs(i+1,a|1<<i);}
 }
 dfs(0,0);stats[found?3:2]++;if(found){surv.push(inds);if(examples.length<5)examples.push([inds,dim,tested]);}
}if(stats2.join()!=="291,60,0"||stats3.join()!=="480,0,2367,78")throw Error("abstract radius");
```
