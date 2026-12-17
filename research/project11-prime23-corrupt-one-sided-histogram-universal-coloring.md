# One universal four-color authenticated lookup after a corrupt one-sided histogram

The [one-sided physical-overwrite audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41b3cd1ad309ae43de11dd7360688a2b7767bdf9/sources/project11-prime23-one-sided-fault-authenticated-fragment.md) gives one adaptive authenticated charge with four symbols if both its site and its value encoding can depend on the histogram. **The encoding can actually be fixed in advance** at the same optimal alphabet size. Only the site must adapt.

Normalize the oriented displacement to 1. Keep the same observer: omit {0,1}, allow one arbitrary nonzero-site overwrite in the histogram, and authenticate the true charge at the chosen site. Use this one global lookup on F₂₃:

| Symbol | Normalized charge values |
|:--:|:--|
| 0 | 0,2,9,12,17,21 |
| 1 | 3,4,5,7,11,13 |
| 2 | 1,6,8,10,14 |
| 3 | 15,16,18,19,20,22 |

Choose the authenticated site from the **six-site menu {3,5,11,14,17,18}**. Each ambiguous first report has a menu site separating all its surviving charts by the fixed lookup. Four symbols are necessary because some first reports have four distinct possible charts. For this particular coloring, six is the minimum menu size and 39 menus attain it; we do not assert that six is optimal over all possible colorings.

For the packet budget, a single universal **zero/nonzero bit** suffices: after the histogram there is always a site where exactly one of the two possible budgets has only zero plausible charges and the other has only nonzero charges. This is sharp because 22 distinct cross-budget candidate sets are ambiguous. Spare status behaves as before and needs no read. If the physical displacement is d instead of 1, multiply the named site by d and normalize the authenticated charge by d. This is **not** a claim that a raw displacement-independent lookup works without normalization, nor a second untrusted measurement.

## Finite verification

The initial histogram generator is the earlier physical-overwrite census. Deduplicate each candidate set, then check that the coloring is injective at one allowed site. Each such candidate set supplies the bitmask of its good sites. Minimal menus are the transversals of these masks; supersets of other masks can be dropped. For the displayed coloring the 27 minimal masks give the menu count by branching on the first uncovered mask. The two-budget check simply tests disjoint zero masks at a common site.

```js
const p=23,M=x=>(x%p+p)%p,V=Array.from({length:p},(_,i)=>i),U=V.slice(1);
const inv=[0,...U.map(x=>U.find(y=>x*y%p===1))],H=[2,11,20,21,22];
const ell=V.map(x=>{let z=1,v=0;for(const j of U){z=z*x%p;v=M(v+z*inv[j])}return v;});
const G=V.map(c=>c?M(U.reduce((s,d)=>s+(H.includes(d)?0:d===8?2:1)*c*ell[d*inv[c]%p],0)):0);
const rows=U.flatMap(t=>V.map(a=>({t,a,q:V.map(c=>M(t*(G[M(a+c*inv[t])]-G[a])))})));
const map=(()=>{
const p=23,U=Array.from({length:22},(_,i)=>i+1),pair=(x,y)=>23*Math.min(x,y)+Math.max(x,y);
const H=rows.map(({q})=>U.map(x=>pair(q[x],q[(x+1)%p])));
const L=U.map(x=>U.flatMap((u,i)=>u===x?[[i,(u+1)%p]]:(u+1)%p===x?[[i,u]]:[]));
const map=new Map;
for(let i=0;i<rows.length;i++)for(let x=0;x<p;x++)for(let y=0;y<(x?p:1);y++){
 const q=rows[i].q;if(x&&q[x]===y)continue;const h=H[i].slice();
 if(x)for(const [j,v] of L[x-1])h[j]=pair(y,q[v]);
 const k=String.fromCharCode(...h.sort((a,b)=>a-b));(map.get(k)??(map.set(k,[]),map.get(k))).push([i,x,y]);
}

return map;})();

const groups=new Map();
for(const b of map.values()){
 const s=[...new Set(b.map(x=>x[0]))].sort((a,b)=>a-b);
 if(s.length>1)groups.set(s.join(","),s);
}
const c=[0,2,0,1,1,1,2,1,2,0,2,1,0,1,2,3,3,0,3,3,3,0,3];
const menu=[3,5,11,14,17,18];
const tar=i=>{const a=rows[i].a;return a===0?18:a===8?21:G[a]===7?23:22};
const masks=new Set();
let four=0,budget=0;
for(const s of groups.values()){
 if(s.length===4)four++;
 const m=U.reduce((m,x)=>new Set(s.map(i=>c[rows[i].q[x]])).size===s.length?m|1<<(x-1):m,0);
 if(!menu.some(x=>m>>(x-1)&1))throw Error("menu");
 masks.add(m);
 if(new Set(s.map(tar)).size>1){
  budget++;
  if(!U.some(x=>{
   const a=s.filter(i=>rows[i].q[x]===0), b=s.filter(i=>rows[i].q[x]!==0);
   return a.length&&b.length&&new Set(a.map(tar)).size===1&&new Set(b.map(tar)).size===1&&tar(a[0])!==tar(b[0]);
  }))throw Error("zero flag");
 }
}
const Q=[...masks].filter(x=>![...masks].some(y=>x!==y&&(x&y)===y));
let best=24,sol=new Set();
function walk(m){
 const n=m.toString(2).replaceAll("0","").length;
 if(n>best)return;
 const a=Q.find(x=>!(x&m));
 if(!a){if(n<best){best=n;sol=new Set();}sol.add(m);return;}
 for(let p=a;p;p&=p-1)walk(m|(p&-p));
}
walk(0);
if(groups.size!==488||four!==2||budget!==22||Q.length!==27||best!==6||sol.size!==39)throw Error("counts");
```

This is a finite improvement in which the decoder controls *where* to read but not *how* the encoder color-codes that value. It is not terminal Witt reconstruction.
