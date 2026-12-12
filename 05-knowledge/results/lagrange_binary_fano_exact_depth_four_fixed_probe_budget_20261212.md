# The depth-four binary Fano bank needs exactly 28 fixed probes

[Euclid's even-slope bound](https://github.com/eliottcassidy2000/math/commit/cb0e96874b65aac9db55fb1359d92755c45d4105) left the optimal depth-four bank at 24–28 probes. The exact value is **28**. An exhaustive certificate over seven small domains rules out every smaller bank. The known Fano-matched bank attains 28, and literal signatures distinguish all 448 hidden hyperplanes.

## From a lift-spanning condition to pair compatibility

The unknown functional is primitive over Z/16, up to multiplication by units; the report at x is the capped 2-adic valuation of its value. By [Riemann's final-digit criterion](https://github.com/eliottcassidy2000/math/commit/b9654a58ac6ad42a86a9dcb7ba0e3ffacf885dca), the reduction of a bank modulo 8 works iff every hyperplane modulo 8 sees at least two different incident residue directions. To see this, indistinguishable final digits arise if those directions fail to span the residue plane. Conversely, for two different hidden functionals, take a lift to modulus 8 of their common prefix. Among its spanning directions one sees their first differing digit; the reports at that probe are distinct because the probe is incident at the common prefix.

There are seven residue directions and sixteen projective lifts in each, obtained by normalizing the first odd coordinate to 1. The same dimensions apply to projective functionals modulo 8. A probe in residue direction a has three 16-bit coverage masks, one for each Fano plane through a, specifying which lifted hyperplanes contain it. The aggregate coverage of a subset of that direction's lifts is a triple of bitwise unions. Duplicate triples are interchangeable.

For any two directions a,b, look at their unique Fano plane. Their two coverage masks must have full union: a lift missing both could see only the third direction. Conversely the three pair-union conditions on that plane guarantee at least two directions at each lift. Thus there are only 21 binary compatibility constraints across the seven domains; nothing involving three choices must be tested separately.

## Full lower-bound search

The even-slope bound says at least six directions have at least four probes. With fewer than 28, the seventh direction is unique and light. If it is occupied, normalize a chosen point there and two independent heavy points to the three axes, putting the light point on the first axis. If it is empty, take two heavy points whose residues add to the light direction, and a third independent heavy point, and normalize these points to the axes. The absent direction is then e₁+e₂. These normalizations are valid under GL₃(Z/8) because the chosen columns reduce to a basis. No final-digit information is needed for the lower certificate.

For each resulting ordered size profile, retain all possible aggregate coverage triples for each direction, with the forced axis points. Delete any domain entry without a compatible entry in a neighboring domain, repeat to stability, and branch on the smallest remaining domain. Every deletion is forced by a necessary binary constraint; every branch is tried. Repeated probes with the same projective lift add no coverage and cannot make a bank successful.

| Fixed budget | Ordered normalized size profiles | Recursive nodes | Valid bank |
|---:|---:|---:|---:|
| 24 | 1 | 15 | none |
| 25 | 7 | 105 | none |
| 26 | 28 | 665 | none |
| 27 | 84 | 6,229 | none |

The literal upper replay uses one transverse curve of four points per Fano direction, matching each direction to its one omitted plane. It separates all primitive functional classes modulo 16 by their full valuation signatures. The result is for this marked finite return model; it does not settle the fixed-bank asymptotic constant or construct an absolute shtuka.

```js
const parity=x=>x.reduce((s,v,j)=>s|((v&1)<<j),0);
const dot=(x,y)=>x.reduce((s,v,j)=>s+v*y[j],0);
const vec=b=>Array.from({length:3},(_,j)=>b>>j&1);
const d=[1,2,3,4,5,6,7],V=[];
for(let i=0;i<512;i++){
 const v=[i&7,i>>3&7,i>>6&7];if(v.find(x=>x&1)===1)V.push(v);
}
const Q=d.map(a=>V.filter(v=>parity(v)===a));
const Ps=d.map(a=>d.filter(h=>dot(vec(a),vec(h))%2===0));
const pInd=d.map((a,i)=>d.map(b=>Ps[i].findIndex(h=>dot(vec(b),vec(h))%2===0)));
const C=d.map((a,i)=>Q[i].map(x=>Ps[i].map(h=>Q[h-1].reduce((z,y,j)=>z|((dot(x,y)%8===0?1:0)<<j),0))));
const full=65535;
function generate(i,k,axis){
 const M=new Map(),ax=axis?Q[i].findIndex(x=>JSON.stringify(x)===JSON.stringify(vec(i+1))):-1;
 const calc=(n,j,c,b)=>{
  if(!n){const key=c.join(',');if(!M.has(key))M.set(key,{c,b});return;}
  for(let x=j;x+n<=16;x++)if(x!==ax)calc(n-1,x+1,c.map((s,r)=>s|C[i][x][r]),b|(1<<x));
 };
 calc(k-(axis?1:0),0,axis?C[i][ax]:[0,0,0],axis?1<<ax:0);
 return [...M.values()];
}
const domains=d.map((_,i)=>Array.from({length:8},(_,k)=>k===0?[generate(i,k,false),[]]:[generate(i,k,false),[1,2,4].includes(i+1)?generate(i,k,true):[]]));
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
let nodes=0;
function solve(D){
 nodes++;
 let again=true;
 while(again){
  again=false;
  for(let i=0;i<7;i++)for(let j=0;j<7;j++)if(i!==j){
   const p=pInd[i][j],q=pInd[j][i];
   const Y=[...new Set(D[j].map(x=>x.c[q]))];
   if(Y.includes(full))continue;
   const M=new Map(),E=D[i].filter(x=>{
    const c=x.c[p];if(c===full)return true;
    if(!M.has(c))M.set(c,Y.some(y=>(y|c)===full));return M.get(c);
   });
   if(!E.length)return null;
   if(E.length<D[i].length){D[i]=E;again=true;}
  }
 }
 let i=-1;
 for(let j=0;j<7;j++)if(D[j].length>1&&(i<0||D[j].length<D[i].length))i=j;
 if(i<0)return D.map(x=>x[0]);
 for(const x of D[i]){
  const E=D.slice();E[i]=[x];const z=solve(E);if(z)return z;
 }
 return null;
}
function* compositions(k,n){
 if(n===1){yield[k];return;}
 for(let i=0;i<=k;i++)for(const v of compositions(k-i,n-1))yield[i,...v];
}
function run(k){
 const n0=nodes;let profiles=0;
 for(let light=0;light<=Math.min(3,k-24);light++){
  const axisLight=light===0?3:1;
  for(const extra of compositions(k-24-light,6)){
   const S=extra.map(v=>v+4);S.splice(axisLight-1,0,light);
   const D=S.map((v,i)=>domains[i][v][Number([1,2,4].includes(i+1))]);
   profiles++;
   const z=solve(D);
   if(z)return {k,profiles,nodes:nodes-n0,S,points:z.flatMap(({b},i)=>Q[i].filter((x,j)=>b>>j&1))};
  }
 }
 return {k,profiles,nodes:nodes-n0};
}
const chosen=[],used=new Set();
function match(i){
 if(i===7)return true;
 for(const h of Ps[i])if(!used.has(h)){
   used.add(h);chosen.push(h);
   if(match(i+1))return true;
   chosen.pop();used.delete(h);
 }
 return false;
}
if(!match(0))throw Error('Fano matching');
const bank=d.flatMap((a,i)=>{
 const y=vec(a),h=chosen[i],z=vec(d.find(b=>b!==a&&dot(vec(b),vec(h))%2===0));
 return [0,1,2,3].map(k=>y.map((v,j)=>(v+2*k*z[j])&7));
});
function depth(v){
 let j=0;
 while(j<4&&v%2===0){j++;v/=2;}
 return j;
}
const signatures=new Set();
for(let i=0;i<4096;i++){
 const h=[i&15,i>>4&15,i>>8&15];
 if(h.find(v=>v&1)!==1)continue;
 const s=bank.map(x=>depth(dot(x,h))).join('');
 if(signatures.has(s))throw Error('collision');signatures.add(s);
}
if(bank.length!==28||signatures.size!==448)throw Error('bad upper cert');
const log=[24,25,26,27].map(run);
if(log.some(q=>q.points)||log.map(q=>q.nodes).join()!=='15,105,665,6229')
 throw Error('bad lower cert');
console.log({log,bank,signatures:signatures.size});
```
