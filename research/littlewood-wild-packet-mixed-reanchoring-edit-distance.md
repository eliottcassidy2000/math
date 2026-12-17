# Moving the marked zero before editing the split wild inventory

The [fixed-origin census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/08d82f99b87a2cfee12bf5716a70e3040db439c4/sources/project11-prime23-packet-edit-distance-from-minimum.md) found that a fixed 415-root optimum takes at least five packet edits to attain a no-spare collision. The [reanchoring law](https://github.com/eliottcassidy2000/math/blob/c67a06f2779723d6752cd580b5dffabe2154b265/research/littlewood-wild-packet-origin-budget-spectrum.md) instead moves zero at no packet-edit cost. Choose one origin and then allow named edits at that origin. Exclude the choices already no-spare if asking about genuine repair.

At 23 the sharp mixed cost among origins that still need the spare is **three packet edits**. Exactly two origins attain it in the named representative; each begins at 22 packets and adds three, ending at 25:

| original coordinate chosen as zero | additions in new coordinates | final holes | final top mark |
|---:|:---|:---|---:|
|6|16,19,22|5,14,15|12|
|15|5,10,20|6,7,19|13|

Each repair fills two holes and tops up one occupied residue. The common charge before editing is 2 at both origins: in the original chart the hole charge is 7 and G(6)=G(15)=5. The addition vectors remove charge 2 at each surviving hole.

The nearest-distance histogram is 0:5, 3:2, 4:9, 5:7. Neither one nor two edits repairs any origin that still needs a spare. The two three-edit witnesses are unique at their respective origins. This complements the [separate fixed-budget result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f292435fbbd9d95fa26f7fc85fa3cb8292c4f644/sources/project11-prime23-marked-inventory-edit-distance.md): if the target is 20 packets, a free origin change cannot improve six edits. Moving zero constructs a new inventory; this is not a path metric permitting alternating edits and reanchoring, or a terminal Witt construction.

## Replay

Enumerate disjoint nondecreasing deletion and addition multisets, so each neighbor appears once. Apply the [hole-flow test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/acca50f8943be88d454c1869c688e7e2beb38031/sources/project11-split-wild-finite-log-hole-flow.md) with charge 0 and reject zero top mark. With no holes the square linear matrix has rows j=1,…,22, a Vandermonde times the invertible row factors j, so the no-spare test is vacuous. The [global budget census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7e92e69c53336f146d3e2f8a149b42bc6a873b56/sources/project11-split-wild-complete-budget-tail-at-23.md) excludes outcomes under 20. Counts transfer along dilation.

```js
const p=23,H=[2,11,20,21,22],M=x=>(x%p+p)%p, inv=Array.from({length:p},(_,x)=>Array.from({length:p},(_,i)=>i).find(i=>i*x%p===1)||0);
const ell=Array.from({length:p},(_,t)=>{let x=1,r=0;for(let j=1;j<p;j++){x=x*t%p;r=M(r+x*inv[j])}return r});
const Q=Array.from({length:p},(_,c)=>Array.from({length:p},(_,u)=>M(c*ell[M(u*inv[c])])));
const m=Array.from({length:p},(_,x)=>x===0?5:H.includes(x)?0:x===8?2:1);
function scan(a,goal){
 const V=Array.from({length:p},(_,u)=>u?m[M(u+a)]:0),w=23-m[a], del=Array(p).fill(0);
 const g=V.reduce((s,v,u)=>s+u*v,0);
 function scanShell(d){
  let n=0,first=null,bw={};
  function accept(g, ww){
   if(g%p===0)return;
   for(let c=1;c<p;c++)if(!V[c]){let x=0;for(let u=1;u<p;u++)x+=Q[c][u]*V[u];if(x%p!==0)return;}
   n++;bw[ww]=(bw[ww]||0)+1; if(!first)first=V.slice();
  }
  function plus(i,lo,g,ww){if(!i)return accept(g,ww);for(let u=lo;u<p;u++)if(!del[u]){V[u]++;plus(i-1,u,g+u,ww);V[u]--;}}
  function minus(i,lo,g,adds,ww){if(!i)return plus(adds,1,g,ww);for(let u=lo;u<p;u++)if(V[u]){V[u]--;del[u]++;minus(i-1,u,g-u,adds,ww);del[u]--;V[u]++;}}
  for(let r=0;r<=d;r++){let ww=w+d-2*r;if(goal!==null?goal!==ww:ww<20)continue;minus(r,1,g,d-r,ww);}
  return n?{d,n,bw,first}:null;
 }
 for(let d=0;d<=5;d++){let r=scanShell(d);if(r)return r;}
 return null;
}
const out=m.map((x,a)=>({a,w:23-x,any:scan(a,null)}));
const hist=out.reduce((r,o)=>(r[o.any.d]=(r[o.any.d]||0)+1,r),{});
if(JSON.stringify(hist)!=='{"0":5,"3":2,"4":9,"5":7}')throw Error(JSON.stringify(hist));
if(JSON.stringify(out.filter(o=>o.any.d===3).map(o=>[o.a,o.any.n]))!=='[[6,1],[15,1]]')throw Error('witness count');
console.log(out.filter(o=>o.any.d===3));
```
