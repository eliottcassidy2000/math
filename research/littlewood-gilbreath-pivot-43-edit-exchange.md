# The 69-cut Gilbreath carry exchange preserves an exact 43-edit cost

For the [finite five-row pivot at cut 1985](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md), fix any true prefix of length 29–44. In each carry branch require that the candidate match **every endpoint from its own earliest possible return onward**. Price one edit for each half-gap differing from the measured tape, regardless of magnitude. Both branches require exactly **43 edits**, but distribute them differently:

| Endpoint excess at 1985 | Earliest permanent endpoint return | Edits through 1985 | Edits after 1985 | Number of minimum-edit full tapes |
|---|---:|---:|---:|---:|
| −16 | 5803 | 7 | 36 | 1 |
| 0 | 5872 | 6 | 37 | 3 |

The unique optimal −16 tape and one of the three exact-carry optima differ only in moving an 8-unit half-gap reduction: the former spends it at cut **1115** (14→6), the latter at **5872** (11→3). Those half-gap changes give endpoint changes of 16. All the other 42 changed half-gaps are identical in this paired witness. In particular the 69-cut return difference need not be understood as a more edited tape: the fixed cost changes position.

## Exactness

Up to append 91 keep the full diagonal and a past wall-failure flag; after it the flag is settled under the established [five-row depth-90 bulk reset](https://github.com/eliottcassidy2000/math/blob/d48e93ffff85f05cb4b08e2d9b6865024d04b280/research/hadamard-gilbreath-five-row-exact-reset-90.md), and the five color rows depend solely on the first six integer slots. Track lexicographic costs (half-gap sum, then changed half-gap count) and count ties. For the two carries at the pivot, retain the minimum sum and, if present, that minimum plus 8. The residue condition places all sums in the same class mod 8. A prefix costing more than the local minimum plus 8 cannot reach either of the two target totals at the same final state: substituting the local minimum and leaving the suffix unchanged would produce a smaller total than the global minimum there.

For the tail fix the common shallow state at 1985 and compute the minimum return amount with the same edit tie-break. At the earliest endpoint return, screen every state that attains the required amount by following the forced actual gap suffix. Exactly one state survives in each branch; it is not assumed in advance that the tape rejoins the true shallow state. The two survivors rejoin at 5804 and 5873, and the minimizing post-pivot paths are unique. Prefix and suffix paths concatenate at the shared integer diagonal, so the counts multiply. The endpoint prefix lengths 29 and 44 have the same optima and the same number of minimizers. All intervening prefix lengths give nested feasible sets, so those conclusions hold throughout.

This prices the earliest permanent-return witnesses from the finite supplied-color model, not all bad tapes, generic noise, or prime gaps beyond this panel.

```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function earlyBits(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),1n]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const base=(a[0]&7)||8; const cost=c<<BigInt((u-base)/8);Q.set(r,(Q.get(r)??0n)|cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;


function put(P,k,c,e,how,old,n,u){
 let A=P.get(k);
 if(!A)P.set(k,A=[]);
 if(A.length&&c>A[0].c+8)return;
 let x=A.findIndex(a=>a.c===c);
 if(x<0)x=A.length;
 else if(A[x].e<e)return;
 else if(A[x].e===e){A[x].count+=how;return;}
 A[x]={c,e,count:how,ed:u===actual[n-1]?old:[...old,[n,actual[n-1],u]]};
 A.sort((x,y)=>x.c-y.c);
 if(A.length>1&&A[1].c>A[0].c+8)A.pop();
}
function run(J){
 let P=new Map([[ch(trueD[J]),[{c:0,e:0,count:1n,ed:[]}]]]),peak=1;
 for(let n=J+1;n<=91;n++){
  const Q=new Map(),a=colors[n],ref=actual[n-1];
  for(const [k,A] of P)src:for(let u=a[0]%8||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===91&&!b)continue;
   const z=n===91?pack(f):ch(f)+(b?"!":"");
   for(const x of A)put(Q,z,x.c+u-ref,x.e+Number(u!==ref),x.count,x.ed,n,u);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 for(let n=92;n<=1985;n++){
  const Q=new Map(),ref=actual[n-1];
  for(const [a,L] of P)arcs(a,n,(b,u)=>{for(const x of L)put(Q,b,x.c+u-ref,x.e+Number(u!==ref),x.count,x.ed,n,u)});
  P=Q;peak=Math.max(peak,P.size);
 }
 const L=P.get(5368984065);
 return {J,peak,L:L.map(o=>({...o,count:String(o.count)}))};
}

function verifyTrace(ed,delta,from,join){
 let d=[],a=[],p=0,bad=false;const fixes=new Map(ed.map(([i,old,u])=>[i,[old,u]]));
 for(let n=1;n<=N;n++){
  const ref=actual[n-1], pair=fixes.get(n),u=pair?pair[1]:ref;
  if(pair&&(pair[0]!==ref||u<1||u>36||((u-ref)&7)))throw Error("invalid edit");
  d=step(d,u);a=step(a,ref);p+=u-ref;
  if(d.some((v,j)=>j<=5&&n!==j+1&&((v^a[j])&7)))throw Error("color");
  if(n<=91&&d.at(-1)>1)bad=true;
  if(n===1985&&(p!==delta||pack(d)!==seed))throw Error("center");
  if(n>=from&&p)throw Error("late endpoint");
  if(n===join&&pack(d)!==pack(a))throw Error("return");
 }
 if(!bad)throw Error("not a bad tape");
}
const seed=5368984065,M=1985;
if(trueD[44].length!==44||trueD.slice(1,45).some(d=>d.at(-1)>1))throw Error("fixed prefix");
let L=new Map([[seed,{c:0,e:0,count:1n,ed:[]}]]),out=[],peak=1;
for(let n=M+1;n<=5873;n++){
 const Q=new Map(),u0=actual[n-1];
 for(const [a,o] of L)arcs(a,n,(b,u)=>{
   const c=o.c+u-u0,e=o.e+Number(u!==u0),v=Q.get(b);
   if(!v||c<v.c||c===v.c&&e<v.e)Q.set(b,{c,e,count:o.count,ed:u!==u0?[...o.ed,[n,u0,u]]:o.ed});
   else if(c===v.c&&e===v.e)v.count+=o.count;
 });
 
  L=Q;peak=Math.max(peak,L.size);
  if(n===5803||n===5872){
    const z=n===5803?8:0, target=[];
    for(const [a,o] of L)if(o.c===z){
      let x=a,join=0,ok=true;
      for(let t=n;t<=N;t++){
       if(x===pack(colors[t])){join=t;break;}
       if(t===N)break;
       let next=null;
       arcs(x,t+1,(b,u)=>{if(u===actual[t])next=b;});
       if(next===null){ok=false;break;}
       x=next;
      }
      if(ok)target.push({state:a,join,e:o.e,count:String(o.count)});
    }
    if(Math.min(...[...L.values()].map(v=>v.c))!==z||target.length!==1||target[0].join!==n+1||target[0].e!==(n===5803?36:37)||target[0].count!=="1")throw Error("late return support");
  }

 if([5802,5803,5804,5871,5872,5873].includes(n)){
  const min=Math.min(...[...L.values()].map(o=>o.c));
  const at=L.get(pack(colors[n]));out.push({n,min,at:at?{...at,count:String(at.count)}:null});
 }
}


const U=out.find(o=>o.n===5804).at, V=out.find(o=>o.n===5873).at;
if([U.c,U.e,U.count,V.c,V.e,V.count].join()!=="8,36,1,0,37,1")throw Error("wrong suffix totals");
const count=[];
for(const j of [29,44]){
 const T=run(j).L;
 if(T.map(a=>[a.c,a.e,a.count].join()).join("/")!=="-8,7,1/0,6,3")throw Error("wrong prefix totals");
 verifyTrace([...T[0].ed,...U.ed],-8,5803,5804);
 verifyTrace([...T[1].ed,...V.ed],0,5872,5873);
 count.push([j,T[0].e+U.e,T[1].e+V.e,T[0].count,T[1].count]);
}
console.log({count,exchange:[1115,5872]});

```
