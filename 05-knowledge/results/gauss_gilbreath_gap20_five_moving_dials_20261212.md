# Five moving prime dials suffice for every shortest width-two transport

Littlewood counted the [width-two paths](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec) and [double-move polynomial](https://github.com/eliottcassidy2000/math/commit/5cfd2532886f7263a4c600881501f4c227872f2e) through the unique 844 pivot. This refines the polynomial by *which primes ever move*. Keep the wheel 89# plus {103,127}, all six base words, a floor of 198 sites, the worse endpoint’s binary-depth cap, and shortest physical length with at most two prime residues changed per step. A frozen dial can have different values on different routes, but must stay fixed along its route. Empty residue classes are identified per prime as in Littlewood.

The **unique smallest bank of movable primes** that works for all 130 peak pairs is **{61,71,83,103,127}**. It preserves the minimum total dial cost for every pair, and in fact preserves **all 606,944** minimum-cost canonical address lifts. This is a restriction on which prime dials may move at all, not [which two may move simultaneously](https://github.com/eliottcassidy2000/math/commit/e6630a0278965abf7781df1bb1749bdaeaf496ad) or which physical sites may be swapped.

Let B={61,83,103,127}. Across all shortest width-two routes the exact support of moved primes has just four possibilities:

| Exact moving set | Address lifts |
|---|---:|
|B|1,766,400|
|B plus 71|119,430,720|
|B plus 67 and 71|70,479,360|
|B plus 71 and 73|2,837,280|

Every right peak that omits half-offset 527 (four of 26, so 20 pairs) can use B alone. The remaining 110 require 71 in addition. The 67 branch occurs only when the right peak additionally omits 8 or 297, and the 73 branch occurs only for right peak extra omissions {480,729}. They are mutually exclusive. Their lifts all use at least three double moves; the two-double optimum never uses either prime.

With only the five dials movable, **121,197,120** of 194,513,760 address lifts survive. They still realize **11,414** of 11,752 different shortest board paths. This distinguishes freezing redundant dials from discarding paths: 105 pairs lose no board paths at all, while 25 lose some.

## Exact recurrence and replay

Reuse the unique compatible crossing-address pair of phases 39→18 at prime 61 in half-offset coordinates. Its changed support is {61,127}. On each directed arm from a peak to its pivot, every optimal step adds one required omitted site; a swap may also remove a site absent from the pivot’s omission mask. No other move can be in a shortest arm. Retain the current board and its full canonical address. Augment Littlewood’s polynomial record with (i) the union of all moved-prime bits and (ii) sets of literal board paths before and after forbidding every move touching a frozen coordinate. Combine arm masks by OR with the crossing mask, add double-move exponents plus one, multiply counts. Because the crossing address pair is unique, no compatibility is discarded between the two arms. Minimal supports are kept as antichains to minimize a common bank. The independent count of board paths deduplicates entire ordered board histories, not addresses.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}

const base=packed.reduce((a,b)=>a|b,0n),P=ps.filter(p=>p>2&&p<=89).concat(103,127);
const opts=P.map(p=>{const m=Array(p).fill(0n);U.forEach((x,i)=>m[x%p]|=ids[i]);const seen=new Set();return m.map((v,r)=>[v,r]).filter(([v])=>{if(v&base||seen.has(v))return false;seen.add(v);return true;});});
let c0=new Set([0n]);
for(const o of opts.slice(0,-2)){const z=new Set();for(const m of c0)for(const [x] of o)if(pop(m|x)<=8)z.add(m|x);c0=z;}
const X=[78,280,444,576,828,844,1054,1134,1176,1234].reduce((m,x)=>m|ids[U.indexOf(x/2)],0n),Y=X^ids[U.indexOf(39)]^ids[U.indexOf(18)];
const dCache=new Map(),fiber=new Map();
function entry0(m){if(!dCache.has(m))dCache.set(m,entry(m));return dCache.get(m);}
function addr(m){
 if(fiber.has(m))return fiber.get(m);
 const cl=opts.map(v=>v.filter(([x])=>(x&m)===x)), z=Array(cl.length+1).fill(0n), a=new Uint8Array(cl.length), ans=[];
 for(let i=cl.length-1;i>=0;i--)z[i]=cl[i].reduce((y,[x])=>y|x,z[i+1]);
 function go(i,v){if((v|z[i])!==m)return;if(i===cl.length){ans.push(a.slice());return;}for(const [x,r] of cl[i]){a[i]=r;go(i+1,v|x);}}
 go(0,0n);fiber.set(m,ans);return ans;
}
function cm(a,b){let z=0;for(let i=0;i<a.length;i++)if(a[i]!==b[i])z|=1<<i;return z;}function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}function ham(a,b){return pc(cm(a,b));}
const index=P.indexOf(61), gates=[];
for(const [i,a] of addr(X).entries())for(const [j,b] of addr(Y).entries())if(a[index]===39&&b[index]===18&&ham(a,b)<=2)gates.push([i,j]);
if(gates.length!==1)throw Error("gate "+gates.length);
const mark=ids[U.indexOf(39)], L=[...c0].filter(m=>m&mark),K=[...c0].filter(m=>!(m&mark));
if(L.length!==5||K.length!==26)throw Error("peaks");
const cache=new Map();const kit=[61,71,83,103,127].reduce((m,p)=>m|(1<<P.indexOf(p)),0);
function arm(a,b,limit,hEnd,phase){
 const key=[a,b,limit,hEnd,phase].join();if(cache.has(key))return cache.get(key);
 const n=pop(b&~a), B=addr(b), init=addr(a).map(v=>v[index]===phase?{counts:new Map([[0,1n]]),all:new Set(['']),keep:new Set([''])}:null);
 let A1=new Map([[a,init]]);
 for(let l=0;l<n;l++){
  const next=new Map();
  for(const [m,c] of A1){
   const v=addr(m);
   for(let add=b&~m;add;add&=add-1n){
    const g=add&-add, choices=[m|g];for(let rem=m&~b;rem;rem&=rem-1n)choices.push((m|g)^(rem&-rem));
    for(const j of choices){
     if(pop(j)>10||entry0(j)>limit||pop(j&~b)>n-l-1)continue;
     const aa=addr(j);if(!aa.length)continue;
     const out=next.get(j)??Array(aa.length).fill(null), frag="/"+j.toString(36);
     for(let u=0;u<v.length;u++)if(c[u])for(let k=0;k<aa.length;k++)if(aa[k][index]===phase){
      const e=cm(v[u],aa[k]);if(pc(e)>2)continue;
      const a=c[u],b=(out[k]??={counts:new Map,all:new Set,keep:new Set});
      for(const [k,v] of a.counts){const m=(k>>>4)|e, q=(k&15)+pc(e)-1, j=(m<<4)|q;b.counts.set(j,(b.counts.get(j)??0n)+v);}
      for(const v of a.all)b.all.add(v+frag);
      if((e&kit)===e)for(const v of a.keep)b.keep.add(v+frag);
     }
     if(out.some(Boolean))next.set(j,out);
    }
   }
  }
  A1=next;
 }
 const z=A1.get(b)?.[hEnd];if(!z)throw Error("arm");
 const out=z;
 cache.set(key,out);return out;
}

const gate=cm(addr(X)[gates[0][0]],addr(Y)[gates[0][1]]);
const G=new Map, H=[], AL=L.map(m=>U.filter((x,i)=>m&ids[i])), Z=K.map(m=>U.filter((x,i)=>m&ids[i]));
function minset(X){return [...new Set(X)].sort((a,b)=>pc(a)-pc(b)||a-b).reduce((h,k)=>{if(!h.some(x=>(x&k)===x))h.push(k);return h;},[]);}
const de=x=>P.filter((p,i)=>x>>i&1);
const per=[],DIAL=new Map, kitDIAL=new Map,minExtra={},kitOpt={}, loss={};let BT=0, BK=0;
for(const [i,a] of L.entries())for(const [j,b] of K.entries()){
 const d=Math.max(entry0(a),entry0(b)),l=arm(a,X,d,gates[0][0],39),r=arm(b,Y,d,gates[0][1],18);
 const n=new Map;let lo=20,h=20,kn=0n,alln=0n;
 const x=l.all.size*r.all.size,y=l.keep.size*r.keep.size;BT+=x;BK+=y;loss[x-y]=(loss[x-y]??0)+1;
 for(const [x,u] of l.counts)for(const [y,v] of r.counts){const m=(x>>>4)|gate|(y>>>4),z=u*v,d=(x&15)+(y&15)+1;n.set(m,(n.get(m)??0n)+z);G.set(m,(G.get(m)??0n)+z);
 const id=(m<<4)|d;DIAL.set(id,(DIAL.get(id)??0n)+z);lo=Math.min(lo,d);alln+=z;
 if((m&kit)===m){kitDIAL.set(d,(kitDIAL.get(d)??0n)+z);h=Math.min(h,d);kn+=z;}
 }
 minExtra[h-lo]=(minExtra[h-lo]??0)+1;kitOpt[h]=(kitOpt[h]??0)+1;
 const m=minset([...n.keys()]);H.push(m);per.push([i,j,m.map(de),[...n].map(([a,b])=>[de(a),String(b)])]);
}
const J=H.reduce((prev,k)=>minset(prev.flatMap(x=>k.map(y=>x|y))),[0]);
const C={};for(const [m,w] of G)C[pc(m)]=(C[pc(m)]??0n)+w;
const total=[...G.values()].reduce((a,b)=>a+b,0n);
const mandatory=H.map(x=>x.reduce((s,t)=>s&t)); 
const D=Object.fromEntries(P.filter((p,i)=>mandatory.some(v=>v>>i&1)).map(p=>[p,mandatory.filter(v=>v>>P.indexOf(p)&1).length]));
const out={allMasks:G.size,gate:de(gate),kits:J.map(de),dist:Object.fromEntries(Object.entries(C).map(([k,w])=>[k,String(w)])),total:String(total),mandatory:D,per,A:AL,Z,minExtra,kitOpt,BT,BK,loss,joint:[...DIAL].map(([k,w])=>[de(k>>>4),k&15,String(w)]),allowed:[...kitDIAL].map(([k,w])=>[k,String(w)])};

const corePrimes="61,83,103,127", coreMask=[61,83,103,127].reduce((m,p)=>m|(1<<P.indexOf(p)),0);
if(JSON.stringify(out.kits)!=="[[61,71,83,103,127]]"||out.allMasks!==4||
 out.total!=="194513760"||out.BT!==11752||out.BK!==11414||
 out.minExtra[0]!==130||out.kitOpt[2]!==130||
 out.allowed.reduce((n,[,a])=>n+BigInt(a),0n)!==121197120n||
 kitDIAL.get(2)!==606944n)throw Error("main counts");
for(const [i,j,ms,counts] of per){
 const rr=Z[j].includes(527), s=counts.map(([x])=>x.join(","));
 if(ms.length!==1||ms[0].join(",")!==(rr?corePrimes:"61,71,83,103,127"))throw Error("pointwise kit");
 if(s.includes("61,67,71,83,103,127")!==(Z[j].includes(8)||Z[j].includes(297))||
 s.includes("61,71,73,83,103,127")!==Z[j].includes(480))throw Error("optional dials");
}
const split=Object.fromEntries([...G].map(([m,z])=>[de(m).join(","),String(z)]));
if(split[corePrimes]!=="1766400"||split["61,71,83,103,127"]!=="119430720"||
 split["61,67,71,83,103,127"]!=="70479360"||split["61,71,73,83,103,127"]!=="2837280")throw Error("support counts");
console.log({split,allowed:out.allowed,boardRoutes:out.BK,loss:out.loss});

```
