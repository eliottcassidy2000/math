# Thirty absolute composite exclusions for the eight-gap startup

The [single-49 guard](https://github.com/eliottcassidy2000/math/blob/20fd7a215cc6c14ee680356e13d68c0a8a253364/research/cauchy-gilbreath-eight-span-one-absolute-composite-guard.md) replaces only the wheel at 7 while retaining the wheels at 3 and 5. If instead **no residue tests** are allowed and the bank can only ban specified absolute composite integers wherever they occur, the sharp startup cost is **30 distinct exclusions**, attained by exactly **1,120** banks. The 45 prefix starts, beginning at 3 and ending at 199, and the actual eight-gap span caps are those of [the span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md). Unsafe means at least one of the eight intermediate or final bottoms exceeds one.

* The 11 forced singleton guards are 9, 15, 21, 25, 27, 33, 35, 39, 45, 49 and 51. Each is the only composite on an unsafe tape ending at the exact eighth prime.
* Excluding those gives 10,536,591 remaining tapes, of which 6,469 are unsafe. Grouping unsafe tapes by their composite endpoint sets and deleting supersets leaves 224 constraints. Every one has a witness reaching the exact eighth prime, so changing the upper cap to equality leaves the optimum and all optimum banks unchanged.
* The residual hypergraph has minimum transversal 19. One such choice is 55, 57, 63, 65, 75, 77, 81, 85, 91, 95, 111, 115, 117, 119, 141, 143, 145, 183, 201. The elements 57, 65, 75, 77, 91, 95, 111, 115, 183 occur in all optimal residual banks, but none is individually forced without optimization.

This is a different cost model from the [sixteen ranked wheel tests](https://github.com/eliottcassidy2000/abstract-structures/blob/074ced508764924d3bd1bbca201533aee2f32c5c/concepts/marked-path-jet-comparison/gilbreath-eight-gap-sixteen-ranked-wheel-tests.md). The residue bank covers many absolute sites with one test, whereas the absolute bank identifies the same composite across ranks and across prefixes. Here the arithmetic tensor, read in cumulative simplex coordinates, gives a quotient hypergraph: collapse all unsafe points with the same unordered composite set and discard containing sets. This preserves every feasible bank. For the exact minimum, choose any surviving edge and branch on one element in it; remove all edges containing that element. Minimize recurrence cost over branches, and deduplicate all equal masks when counting the optima.

## Standalone replay

```js
const p=[];for(let x=3;x<=300;x+=2){let ok=true;for(let d=3;d*d<=x;d+=2)if(x%d===0)ok=false;if(ok)p.push(x)}
function app(E,x){let a=[x];for(let y of E){x=Math.abs(x-y);a.push(x)}return a}
function bad(E,P,A){for(let x of A){E=app(E,(x-P)/2);if(E.at(-1)>1)return true;P=x}return false}
let rows=[], E=[], mandatory={};
for(let n=0;n<=44;n++){
 let P=p[n],T=p[n+8],S=(T-P)/2;if(n)E=app(E,(P-p[n-1])/2);rows.push({n,P,S,E});
 let A=p.slice(n+1,n+9);
 for(let x=P+2;x<T;x+=2)if(!p.includes(x))for(let i=0;i<8;i++){
  let B=A.filter((_,j)=>j!==i).concat(x).sort((a,b)=>a-b);
  if(bad(E,P,B)){mandatory[x]??={P,B};break}
 }
}
if(Object.keys(mandatory).join()!=="9,15,21,25,27,33,35,39,45,49,51")throw Error("singleton witnesses");
const isP=x=>p.includes(x);
const forced=new Set(Object.keys(mandatory).map(Number)), clauses=new Map;
let count=0, survivors=0;
for (let {P,S,E} of rows){
 const T=P+2*S,A=[];
 for(let x=P+2;x<=T;x+=2)if(!forced.has(x))A.push(x);
 const stack=Array.from({length:9},()=>new Int16Array(E.length+9)), tape=new Int16Array(8);
 stack[0].set(E);
 function walk(i,k,last,hit){
  if(k===8){survivors++;if(!hit)return;count++;let c=Array.from(tape).filter(x=>!isP(x));let key=c.join();
    if(!clauses.has(key))clauses.set(key,{P,tape:Array.from(tape),c});return;}
  let V=stack[k],F=stack[k+1],n=E.length+k;
  for(let j=i;j<=A.length-8+k;j++){let x=A[j],g=(x-last)/2;tape[k]=x;
   if(!hit){F[0]=g;for(let a=0;a<n;a++){g=Math.abs(g-V[a]);F[a+1]=g}}
   walk(j+1,k+1,x,hit||g>1);
  }
 }
 walk(0,0,P,false);
}
let out=[...clauses.values()].sort((a,b)=>a.c.length-b.c.length);
let minimal=[];for(let v of out)if(!minimal.some(z=>z.c.every(x=>v.c.includes(x))))minimal.push(v);

function solve(H){
 const idx=[...new Set(H.flat())].sort((a,b)=>a-b),M=H.map(e=>e.reduce((s,x)=>s|(1n<<BigInt(idx.indexOf(x))),0n)), memo=new Map;
 function min(L){if(!L.length)return 0;const k=L.join(",");if(memo.has(k))return memo.get(k);let u=L[0],best=Infinity;while(u){const b=u&-u;u-=b;best=Math.min(best,1+min(L.filter(h=>!(h&b))));}memo.set(k,best);return best;}
 const answers=new Set;function recover(L,s){if(!L.length){answers.add(s);return;}let u=L[0],v=min(L);while(u){const b=u&-u;u-=b;let R=L.filter(h=>!(h&b));if(min(R)===v-1)recover(R,s|b);}}
 let v=min(M);recover(M,0n);return [v,[...answers].map(s=>idx.filter((_,i)=>s&(1n<<BigInt(i))))];}
const [min,banks]=solve(minimal.map(e=>e.c));
if(min!==19||banks.length!==1120||minimal.length!==224||count!==6469||survivors!==10536591||
  !minimal.every(e=>e.tape.at(-1)===p[rows.find(r=>r.P===e.P).n+8]))throw Error("census");
console.log({forced:[...forced],min,banks,mandatory});
```

No infinite prime-span or renewal bound is inferred.
