# Four outsiders are necessary beyond the pooled minimum Fano lifts

The [twelve minimum full-Fano lifts](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) pool 1,204 permutations. The [two-outsider exclusion](https://github.com/eliottcassidy2000/math/blob/2ff73a729879847c55622b1feed1cb41baf19d04/research/septenary39-two-outside-minimum-invariant-lifts-excluded.md) excludes rounding that pool with two external rows. **Three outsiders still do not suffice.** This neither rules out an asymmetric width-39 bank nor assumes it must have an automorphism.

Instead of preselecting triples of outsiders, the exact cover has a budget for them. By symmetry choose the outsider in the earliest Fano orbit, move it to the representative, and include it. All rows of the pool stay available. Only outsiders in that orbit or later ones may be chosen for the remaining at-most-two outsider slots. This normalization is complete because the numeric ordering of full orbits cannot change under the acting group. There are 30 rooted tests.

For an outstanding cell of demand d, let a be the number of active pool rows that cover it, o the corresponding outsider count, and b the remaining outsider budget. If a+min(b,o)<d, the branch is impossible. Else branch over the distinct active rows filling one cell in their list order, decreasing the outsider budget when appropriate. The choice of pivot is just a work-saving estimate. In the important b=1 case, the one outsider must cover **every** cell with d>a. Intersect those lists of active outsider rows at once, then solve the remaining table with no outsider budget. This avoids enumerating irrelevant triples. Capacity enforcement and the no-repeat rule are exact: when a cell fills all rows through it are blocked, and a selected row itself is also blocked until backtracking.

The scan used **199,685 full residual nodes**, with no cap reached and no solution. It allows any bank with one to three outsiders; zero outsiders were already ruled out. The exclusions test actual simultaneous transport rather than a modular or fractional relaxation.

## Replay

Run the [minimum-lift carrier replay](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through the `lift carrier` assertion. Then append:

```js

const I=perms.map(cells), N=I.length,K=1225;
const idxP=new Map(perms.map((P,i)=>[P.join(""),i]));
const cheap=new Uint8Array(N);for(const P of all)cheap[idxP.get(P.join(""))]=1;
const orId=new Uint8Array(N);
const repr=[...C.keys()].map((p,i)=>{for(const h of GA){orId[idxP.get(act([...p].map(Number),h).join(""))]=i;}return idxP.get(p);});
const H=Array.from(desired,()=>[]);I.forEach((z,i)=>z.forEach(k=>H[k].push(i)));
const cap=3;
function run(minor,R,lim){
 const A=new Int16Array(K),B=new Int16Array(K), blocked=new Int16Array(N), T=desired.slice();
 let nodes=0,timeout=false;const chosen=[R];let Wit=null;
 for(let i=0;i<N;i++){
  if(!cheap[i]&&orId[i]<minor){blocked[i]=1;continue;}
  for(const k of I[i])(cheap[i]?A:B)[k]++;
 }
 function kill(i){if(!blocked[i]++){const X=cheap[i]?A:B;for(const k of I[i])X[k]--;}}
 function up(i){if(!--blocked[i]){const X=cheap[i]?A:B;for(const k of I[i])X[k]++;}}
 function add(i){kill(i);for(const k of I[i])if(!--T[k])for(const j of H[k])kill(j);}
 function un(i){for(const k of I[i])if(!T[k]++)for(const j of H[k])up(j);up(i);}
 function f(b){
  if(++nodes>lim){timeout=true;return true;}
  let c=-1,score=1e9,mandatory=[],force2=[];
  for(let k=0;k<K;k++)if(T[k]){
   const d=T[k],a=A[k],o=b?B[k]:0;
   if(a+Math.min(b,o)<d)return false;
   if(d>a)mandatory.push(k);
   if(d-a===2)force2.push(k);
   const s=d===1?a+o:a*(a-1)/2+a*o+(b>=2?o*(o-1)/2:0);
   if(s<score){score=s;c=k;}
  }
  if(c<0){Wit=chosen.slice();return true;}
  if(b===1&&mandatory.length){
    c=mandatory.reduce((u,v)=>B[u]<=B[v]?u:v);
    for(const i of H[c])if(!cheap[i]&&!blocked[i]&&mandatory.every(k=>I[i].includes(k))){
      add(i);chosen.push(i);const ok=f(0);chosen.pop();un(i);if(ok)return true;
    }
    return false;
  }
  if(force2.length)c=force2.reduce((u,v)=>B[u]<=B[v]?u:v);
  const L=H[c];
  function go(a,b){
    if(!T[c])return f(b);
    for(let l=a;l<L.length;l++){const i=L[l],pay=1-cheap[i];if(blocked[i]||pay>b)continue;
      add(i);chosen.push(i);const ok=go(l+1,b-pay);chosen.pop();un(i);if(ok)return true;
    }
    return false;
  }
  return go(0,b);
 }
 add(R);f(cap-1);
 return {minor,nodes,timeout,Wit:Wit?.map(i=>perms[i].join(""))};
}

const result=[];
for(let i=0;i<repr.length;i++)if(!is.has(i)){
 const r=run(i,repr[i],400000);
 if(r.timeout||r.Wit)throw Error(JSON.stringify(r));
 result.push([i,r.nodes]);
}
const expected=[[1,31573],[4,29922],[5,14492],[6,22780],[7,18665],[8,8224],[12,27869],[13,5155],[14,5045],[15,4195],[16,4549],[17,3811],[18,4830],[19,2788],[20,2964],[21,2634],[22,2157],[23,1560],[24,1734],[26,1231],[28,1365],[30,853],[31,202],[32,358],[33,236],[34,106],[36,86],[41,142],[43,110],[44,49]];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error("rooted census");
console.log(result);
```
