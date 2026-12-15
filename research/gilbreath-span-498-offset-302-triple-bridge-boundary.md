# The directed radius-one boundary at physical offset 302

Start with the [closed pair-rewrite component](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md): all positions are half-offsets in the enumerator, so physical offset 302 is x=151. Allow one triple rewrite from an old vertex only if it produces a one-hole assignment with hole x. No subsequent pair closure is included in this count.

| Old sources | New targets | Edges | Targets with one / two old neighbors |
|---:|---:|---:|---:|
| 154 | 90 | 154 | 26 / 64 |

All 154 edges change exactly the primes 47, 97 and 113. Every old assignment covers x at exactly one prime, 47, hence that coordinate is forced into every bridge. All successful old rows have residues (10,26,*) at (47,97,113). The new rows have (32,*,10). The remaining residue at 97 is one of 43, 57, 58, 78. Thus the boundary has one coordinate support, but is not a single edge or a single new assignment.

## Reproduction and exhaustiveness

Take the pinned pair replay through the end of its component enumeration, insert `return q;` immediately before the optional block computing graph distances, and replace the final calls by `const states=component(R,O);`. Then run below. For each old row, all locations currently covering the proposed hole must change; choose the rest of the three slots exhaustively. Freeze the other slots, remove the designated hole from the residual demand, and branch on the first uncovered position. In every completion some unused slot covers that position, and the residue of that slot is uniquely determined. If coverage is complete with slots still unused, enumerate all legal changed residues on those slots. It is important to keep this last case; otherwise the count does not certify the entire radius-one boundary.

```js

const x=151, U=Array.from({length:250},(_,i)=>i).filter(t=>!O.includes(t)), P=R.slice(0,-1).map(([p])=>p), N=P.length, F=(1n<<BigInt(U.length))-1n;
const b=U.map((_,i)=>1n<<BigInt(i)), X=b[U.indexOf(x)], ind=new Map(b.map((v,i)=>[v,U[i]])), all=P.map(p=>Array.from({length:p},(_,r)=>U.reduce((m,t,i)=>m|(t%p===r?b[i]:0n),0n)));
const safe=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>r!==x%p&&!O.some(t=>t%p===r)));
const B=new Set(states), T=new Map(), E=new Set(), supports=new Map(), forcedH=new Map();let trials=0, oldTarget=0;
function work(s){
 const a=Array.from(s,c=>c.charCodeAt(0)),v=a.map((r,i)=>all[i][r]), cover=a.flatMap((r,i)=>r===x%P[i]?[i]:[]);
 forcedH.set(cover.length,(forcedH.get(cover.length)||0)+1);
 if(cover.length===0){oldTarget++;return}
 if(cover.length>3)return;
 const opt=P.map((p,i)=>safe[i].filter(r=>r!==a[i]));
 const row=a.slice();
 function check(S){
  trials++;
  const C=S.reduce((m,i)=>m|(1n<<BigInt(i)),0n), rest=(F^v.reduce((m,z,i)=>C&(1n<<BigInt(i))?m:m|z,0n))^X;
  if(!rest) throw Error("unexpected no residual");
  function fill(left,Bs){
    if(!left){
     if(Bs.length){let [j,...J]=Bs;for(const r of opt[j]){row[j]=r;fill(0n,J)}row[j]=a[j];return;}
     const t=String.fromCharCode(...row); if(B.has(t))throw Error("target old");T.set(t,S);const key=s+"|"+t;
     if(!E.has(key)){E.add(key);const ps=S.map(i=>P[i]).join(",");supports.set(ps,(supports.get(ps)||0)+1)}return;
    }
    if(!Bs.length)return;
    const y=ind.get(left&-left);
    for(const j of Bs){const r=y%P[j];if(!opt[j].includes(r))continue;row[j]=r;fill(left&~all[j][r],Bs.filter(i=>i!==j));row[j]=a[j];}
  }
  fill(rest,S);
 }
 const avail=P.flatMap((_,i)=>cover.includes(i)?[]:[i]);
 function subsets(at,S){if(S.length===3){check(S.slice().sort((a,b)=>a-b));return;}for(let i=at;i<=avail.length-(3-S.length);i++)subsets(i+1,[...S,avail[i]]);}
 subsets(0,cover);
}
for(const s of states)work(s);
const old=new Set([...E].map(e=>e.slice(0,N))), deg=new Map();for(const e of E){const t=e.slice(-N);deg.set(t,(deg.get(t)||0)+1)}
const dH={};for(const d of deg.values())dH[d]=(dH[d]||0)+1;
console.log({trials,forcedH:[...forcedH],oldTarget,sources:old.size,targets:T.size,edges:E.size,supports:[...supports],dH});
```

This is a finite residue-blocker claim, not an assertion that a corresponding packet of consecutive primes exists.
