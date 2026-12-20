# Fourteen prime tests protect the same nineteen coarse seams against one missed rejection

Start with the [optimal five-test wheel](https://github.com/eliottcassidy2000/math/blob/268b2530a21bbd023bb4ff31bb2df6642837dfe8/research/gauss-gilbreath-period-four-five-test-optimal-common-wheel.md) for the 19 actual prime windows. Retain band/parity and endpoint sum, without imposing periodicity on competing completions. A false completion has a rejection list of all primes dividing its composite candidate positions. A panel that remains valid after any one erased or falsely passing test must hit every rejection list at least twice. This is also sufficient.

Across the 174 false completions, the exact minimum is **14**. Every optimal panel contains {3,5,7,23,47,229,85439,310867,3913093,6521833} and independently one from {11,9781}, one from {383,487}, and two from {1259,2137,3539,6007}. There are **24** optimal panels. The modulus 6,521,833 is unavoidable regardless of panel size: one false tape has rejection list {3,6521833} and needs both. The same list makes it impossible to tolerate two missed rejections using any panel of distinct primes. This protects against false acceptance, not false rejection.

## Exact replay

Reconstruct the rejection lists by trial division; prime tests outside their union cannot help. Branch on the requisite number of missing elements in an unsatisfied list. Every feasible extension contains at least one branch. Prune only against a known cardinality upper bound or a provably unfillable list. This tests all primes without an arbitrary prime cutoff.

```js
function run(){
function pf(u){let D=[];for(let j=2;j*j<=u;j+=(j===2?1:2))if(u%j===0){D.push(j);while(u%j===0)u/=j}if(u>1)D.push(u);return D}
const prime=n=>{const z=pf(n);return z.length===1&&z[0]===n};
const apex=a=>{for(let b=a.slice();;){if(b.length===1)return b[0];b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));}}
let bad=[],good=[];
const SEAMS=[[25763,25873],[1453877,1453957],[2266427,2266519],[5056673,5056811],[5238007,5238083],[6728047,6728201],[7562777,7562869],[9743653,9743729],[10266241,10266371],[15434851,15434999],[15769517,15769631],[16783043,16783159],[17727727,17727799],[19334057,19334167],[19508077,19508261],[19565393,19565551],[192547,192629],[932521,932647],[12646891,12647009]];
for(const [x,y] of SEAMS){
 const P=[];for(let j=x;j<=y;j+=2)if(prime(j))P.push(j);
 const a=P.slice(1).map((p,i)=>(p-P[i])/2);
 const boxes=a.map(x=>x<3?[x]:[0,2].map(k=>3+4*Math.floor((x-3)/4)+((x-3)&1)+k));
 function walk(j,z,V,div){
  if(j===a.length){if(z===y){if(apex(V)!==1)bad.push([x,V,[...div].sort((a,b)=>a-b)]);else if(!div.size)good.push([x,V])}return;}
  for(let h of boxes[j]){let w=z+2*h;if(w>y)continue;let D=new Set(div);if(!prime(w))for(let p of pf(w))D.add(p);walk(j+1,w,[...V,h],D);}
 }
 walk(0,x,[],new Set());
}
return {bad,good};
}


const {bad,good}=run(), lists=bad.map(r=>r[2]);
if(bad.length!==174||good.length!==19)throw Error("census");
let best=Infinity,sol=new Set(),calls=0;const use=new Set();
function go(){
 calls++;if(use.size>best)return;let V=null,def=0;
 for(const L of lists){const A=L.filter(p=>!use.has(p)),k=2-(L.length-A.length);
  if(k<=0)continue;if(A.length<k)return;if(!V||A.length-k<V.length-def){V=A;def=k;}}
 if(!V){if(use.size<best){best=use.size;sol.clear();}sol.add([...use].sort((a,b)=>a-b).join(","));return;}
 if(use.size+def>best)return;
 if(def===1)for(const p of V){use.add(p);go();use.delete(p);}
 else for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  use.add(V[i]);use.add(V[j]);go();use.delete(V[i]);use.delete(V[j]);}
}
go();
const fixed=[3,5,7,23,47,229,85439,310867,3913093,6521833],Q=[1259,2137,3539,6007],expected=new Set();
for(const a of [11,9781])for(const b of [383,487])for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)
 expected.add([...fixed,a,b,Q[i],Q[j]].sort((a,b)=>a-b).join(","));
if(best!==14||sol.size!==24||[...sol].some(x=>!expected.has(x)))throw Error("panels");
if(!lists.some(L=>String(L)==="3,6521833"))throw Error("size-two obstruction");
console.log({best,panels:sol.size,calls});
```

This prices a robust coarse certificate for local prime windows, not a new bound on the anchored row-110 leading wall.
