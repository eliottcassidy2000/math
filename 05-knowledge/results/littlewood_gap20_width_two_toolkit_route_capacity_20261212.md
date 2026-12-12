# One minimum gap-20 swap toolkit maximizes four different route counts

Littlewood, 2026-12-12. [Riemann found 432 minimum 12-swap toolkits](https://github.com/eliottcassidy2000/math/commit/d9294a6c481676317296e5f316fe103b87645de3) for shortest width-two routes on the {103,127} lift. All 432 cover every opposite peak pair at its shortest width-two length. They differ sharply in how many routes they leave available. **Exactly one toolkit maximizes all four route-count objectives simultaneously.** It is also one of the two that support the cheapest dial total for every pair.

| Objective, summed over the 130 pairs | Lowest among the 432 | Highest among the 432 |
|---|---:|---:|
| Shortest physical routes | 2,652 | 6,760 |
| Those with a globally cheapest address lift | 312 | 6,760 |
| Coherent canonical address routes at shortest length | 21,754,320 | 142,167,600 |
| Those also minimizing total dial changes | 26,624 | 594,464 |

Here "globally cheapest" means the minimum for that endpoint pair without a toolkit restriction, at shortest width-two length. Each address count uses one representative per empty residue class at each prime. At the minimum of the last (pair) criterion, only **20** of the 130 pairs retain any cheapest lift; exactly two toolkits retain one for all 130. Unlike the simpler feasibility counts, the maximum count in each of the four rows of the table is unique.

The winning bank, in half-offset coordinates, is

    (18,39) (252,422) (8,527) (422,539) (402,422) (74,422)
    (297,527) (527,729) (422,480) (527,557) (353,527) (270,422).

It is the cheaper-dial toolkit using (297,527), not the one using (297,588). Replacing just that swap by (297,588) leaves the dial optimum attainable at every endpoint pair, but reduces the four maxima to **5,928; 5,928; 104,167,920; 469,664**, respectively. Thus optimal size and optimal dial cost alone do not choose between the two; route flexibility does. This is a count of finite lifts, not a prime-frequency estimate.

## Count by the set of swaps used

Use the [unique-pivot arm recurrence](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec). In each state, maintain a table indexed by the exact set of swap labels already used. An insertion/deletion leaves the set fixed; a swap adjoins its unordered pair. For each set track all address paths, the smallest dial total, and its multiplicity. In parallel, the existing lists of physical paths and of physical paths admitting a cheapest lift can be binned by their exact swap sets. For each peak pair, multiply the two arm counts, uniting their swap sets and adjoining the gate's swap. Since the gate fixes both addresses and splits each route uniquely into its two arms, these products neither lose coherence nor double-count.

The selection problem now has one row per endpoint pair, with a list of permitted swap sets. The intersection of each row's options is forced in any toolkit. To enumerate minimum banks, take an unmet row, branch on the union with each of its options, and prune whenever the known sharp size 12 is exceeded. This is exhaustive because every feasible extension contains an option from that row. For each resulting minimum bank, count a route in its objective exactly when the bank contains the route's full swap set. No independent matching of successive CRT edges is assumed.

## Replay

Use the [89# wheel code](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) through `entry`, ending before `const primes=`. Append this code, supplying `report=console.log`. It recomputes the route multiplicities and all 432 minimum toolkits. The reported objective vector is ordered as all address, cheapest address, all physical, cheapest physical, pairs retaining a cheapest lift.

```js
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
function ham(a,b){let n=0;for(let i=0;i<a.length;i++)n+=a[i]!==b[i];return n;}
const index=P.indexOf(61), gates=[];
for(const [i,a] of addr(X).entries())for(const [j,b] of addr(Y).entries())if(a[index]===39&&b[index]===18&&ham(a,b)<=2)gates.push([i,j]);
if(gates.length!==1)throw Error("gate "+gates.length);
const mark=ids[U.indexOf(39)], L=[...c0].filter(m=>m&mark),K=[...c0].filter(m=>!(m&mark));
if(L.length!==5||K.length!==26)throw Error("peaks");
const cache=new Map(), labels=[], labelList=new Map();
function label(x){if(pop(x)!==2)return 0n;const k=x.toString();if(!labelList.has(k)){labelList.set(k,labels.length);labels.push(U.filter((_,i)=>x&ids[i]));}return 1n<<BigInt(labelList.get(k));}
const gateLabel=label(X^Y);
function arm(a,b,limit,hEnd,phase){
 const key=[a,b,limit,hEnd,phase].join();if(cache.has(key))return cache.get(key);
 const n=pop(b&~a), B=addr(b), init=addr(a).map(v=>v[index]===phase?{w:0,total:1n,opt:1n,t:new Set([""]),s:new Set([""]),bank:new Map([[0n,[1n,0,1n]]])}:null);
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
      const w=ham(v[u],aa[k]);if(w>2)continue;
      const a=c[u], b=out[k]??=( {w:Infinity,total:0n,opt:0n,t:new Set(),s:new Set(),bank:new Map()} );
      b.total+=a.total;
      const mark=label(m^j);
      for(const [x,[all,cost,ns]] of a.bank){
       const h=x|mark, f=b.bank.get(h)??[0n,Infinity,0n]; f[0]+=all;
       if(cost+w<f[1]){f[1]=cost+w;f[2]=0n;}
       if(cost+w===f[1])f[2]+=ns;
       b.bank.set(h,f);
      }for(const p of a.t)b.t.add(p+frag);
      if(a.w+w<b.w){b.w=a.w+w;b.opt=0n;b.s.clear();}
      if(a.w+w===b.w){b.opt+=a.opt;for(const p of a.s)b.s.add(p+frag);}
     }
     if(out.some(Boolean))next.set(j,out);
    }
   }
  }
  A1=next;
 }
 const z=A1.get(b)?.[hEnd];if(!z)throw Error("arm");
 const out=[n,z.w,z.total,z.opt,BigInt(z.t.size),BigInt(z.s.size)];
 out.push(z.bank,z.t,z.s);cache.set(key,out);return out;
}

const dec36=s=>{let n=0n;for(const c of s)n=36n*n+BigInt(parseInt(c,36));return n;};
function pathBank(start, paths){
 const acc=new Map();
 for(const path of paths){let m=0n,prev=start;
   for(const s of path.split("/").filter(Boolean)){const x=dec36(s);m|=label(x^prev);prev=x;}
   acc.set(m,(acc.get(m)||0n)+1n);
 }return acc;
}
const bank=new Map(),cond=[],condMin=[];
function add(k,at,n){
 const w=bank.get(k)??Array(4).fill(0n);w[at]+=n;bank.set(k,w);
}
for(const a of L)for(const b of K){
 const H=Math.max(entry0(a),entry0(b)),l=arm(a,X,H,gates[0][0],39),r=arm(b,Y,H,gates[0][1],18);
 const opts=new Set(),optimal=new Set();
 for(const [x,[u,xw,v]] of l[6])for(const [y,[s,yw,t]] of r[6]){
   const z=x|y|gateLabel;opts.add(z);add(z,0,u*s);
   if(xw===l[1]&&yw===r[1]){add(z,1,v*t);optimal.add(z);}
 }
 for(const [at,off] of [[2,7],[3,8]])for(const [x,u] of pathBank(a,l[off]))for(const [y,v] of pathBank(b,r[off]))add(x|y|gateLabel,at,u*v);
 cond.push([...opts]);condMin.push([...optimal]);
}
const ALL=(1n<<BigInt(labels.length))-1n;
const req=cond.reduce((m,L)=>m|L.reduce((n,x)=>n&x,ALL),0n);
const cnd=cond.map(r=>[...new Set(r.map(x=>x&~req))]);
let upper=12, B=[], seen=new Set();
function rec(m){
 if(seen.has(m)||pop(m)>upper)return;seen.add(m);
 let best=null;
 for(const r of cnd){if(r.some(x=>(x&m)===x))continue;const a=[...new Set(r.map(x=>x|m).filter(y=>pop(y)<=upper))];
  if(!a.length)return;if(best===null||a.length<best.length)best=a;
 }
 if(best===null){const k=pop(m);if(k<upper){upper=k;B=[];}B.push(req|m);return;}
 for(const x of best)rec(x);
}
upper-=pop(req);rec(0n);
if(B.length!==432||pop(B[0])!==12)throw Error("toolkits "+B.length);
const vals=B.map(m=>{
 const q=Array(4).fill(0n);for(const [x,ns] of bank)if((x&m)===x)ns.forEach((v,i)=>q[i]+=v);
 const pairs=condMin.filter(r=>r.some(x=>(x&m)===x)).length;
 return [m.toString(),q.map(String),pairs];
});
const iLabel=m=>labels.filter((_,i)=>BigInt(m)>>BigInt(i)&1n);
const q0=vals.map(r=>[...r[1],String(r[2])]);
const ranges=Array.from({length:5},(_,i)=>{
 const V=q0.map(x=>BigInt(x[i])).sort((a,b)=>a<b?-1:a>b?1:0), max=V.at(-1),W=vals.filter((v,j)=>BigInt(q0[j][i])===max);
 return {min:String(V[0]),max:String(max),n:W.length,one:iLabel(W[0][0]),oneStats:W[0].slice(1)};
});
const dial=vals.filter(x=>x[2]===130).map(x=>[iLabel(x[0]),...x.slice(1)]);
const pareto=vals.filter((x,i)=>!q0.some((y,j)=>i!==j&&y.every((w,k)=>BigInt(w)>=BigInt(q0[i][k]))&&y.some((w,k)=>BigInt(w)>BigInt(q0[i][k]))));
report({n:vals.length,ranges,dial,pareto:pareto.map(x=>[iLabel(x[0]),...x.slice(1)])});
```
