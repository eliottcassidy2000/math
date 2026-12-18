# Uniform marked distance ten for any balanced width-39 septenary bank

For any attaining balanced 39-row bank B, the 168 Fano relabelings of B have minimum symmetric-difference distance **at least ten**. The sharpened per-order bounds are:
```
order(g)       2    3    4    7
|B △ gB| ≥    12   10   16   10
```
This is a necessary condition, not a feasibility or sharpness result.

## Odd orders: four runs are insufficient

Use the [forced triple demand](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) and the [oriented interval charge](https://github.com/eliottcassidy2000/math/blob/e0d4674a8cd4a2136bd7395bf6da9b4c578efc28/research/septenary39-singer-exit-trade-bound.md). A run of chosen rows from P through g^{b−1}P has signed boundary v(P)−v(g^b P); it pays one exit. Runs must be disjoint and nonadjacent on a shared orbit. The previous proofs rule out zero through three exits. To test four, discard any run exceeding cell capacity on its own. In the first occupied orbit rotate the earliest chosen start to position zero by applying the same power to all four runs. Sort the four runs by orbit, then start, then length. Index every compatible first pair having the anchor; find its opposite in the last-pair scan. The index uses two deterministic 32-bit linear maps. Equality of both is necessary for every actual cancellation; each match is checked in all 1,225 integer coordinates, then in capacities of the union. An order-three generator is conjugate to (2,3,4) on the basis up to replacing it by its inverse. For order seven use (2,4,3); Frobenius conjugates the exponents 1,2,4 and inversion handles 3,5,6.
```
order   admissible runs   anchors   indexed pairs   exact matches   fitting capacity
  3          7284          2428       8836872              6                0
  7         14532          2076      15060250              0                0
```
The six normalized order-three trades do balance as signed boundaries. They do not correspond to any attaining bank: each overshoots at least one demand. This is why testing endpoint balance and testing realizability are separate.

## Order four: even seven runs do not pay the marked demand

Use the [36 marked cells and weights](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/septenary39-twelve-unmatched-at-order-four.md). No complete orbit pays any marked weight. Each admissible nonfull run pays at most 12, as in [the six-exit exclusion](https://github.com/eliottcassidy2000/math/blob/20709655737876c7361958857201ac4e88446795/research/septenary39-order-four-fourteen-distance.md). Take all 4,760 positive-weight admissible runs, including low-weight ones. At residual marked weight M and budget d, a contributing run must weigh at least M−12(d−1). Choose the uncovered marked cell with the fewest eligible runs, branch over them, and enforce full cell capacities. This relaxation need not enforce separation of runs on a shared orbit: the true bank would pass it anyway. The six-exit result replays in 17 nodes; **seven exits fail in 14,177 nodes**. Consequently the order-four distance is at least sixteen.

## Replay

Use the setup through `cells` of the [sevenfold replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md). Then run the following JavaScript. The largest search uses typed integer pair tables; no optimization software or floating-point test is used to decide admissibility.

```js
const I={desired,perms,cols:perms.map(cells)};
function action(B){
 const g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0));
 const gi=V.map(x=>g.indexOf(x)+1);
 const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
 const ix=new Map(perms.map((P,i)=>[P.join(),i]));
 return perms.map(P=>ix.get(gi.map(x=>gt[P[x-1]-1]).join()));
}
function four(I,G,ell) {
 const K=I.desired.length;
 const seen=new Set(), O=[];
 for(let i=0;i<G.length;i++)if(!seen.has(i)){let j=i,a=[];do{seen.add(j);a.push(j);j=G[j];}while(j!==i);if(a.length===ell)O.push(a);}
 const U=new Int32Array(K),U2=new Int32Array(K);let s=0x9b8af321;
 for(let i=0;i<K;i++){s^=s<<13;s^=s>>>17;s^=s<<5;U[i]=s;}
 for(let i=0;i<K;i++){s^=s<<13;s^=s>>>17;s^=s<<5;U2[i]=s;}
 const f=I.cols.map(C=>C.reduce((a,k)=>(a+U[k])|0,0)), f2=I.cols.map(C=>C.reduce((a,k)=>(a+U2[k])|0,0));
 const L=[],R=[],B=[],mask=[],wall=[],anchors=[],runs=[],h=[],h2=[],c=new Uint8Array(K);
 for(let i=0;i<O.length;i++)for(let a=0;a<ell;a++){
  c.fill(0);let m=0,P=[];
  for(let b=1;b<ell;b++){
   const q=O[i][(a+b-1)%ell];m|=1<<((a+b-1)%ell);P=P.concat(I.cols[q]);
   let ok=true;for(const k of I.cols[q])if(++c[k]>I.desired[k])ok=false;if(!ok)break;
   const v=L.length,l=O[i][a],r=O[i][(a+b)%ell];
   L.push(l);R.push(r);B.push(i);mask.push(m);wall.push(m|1<<((a+ell-1)%ell)|1<<((a+b)%ell));runs.push(P);
   h.push((f[l]-f[r])|0);h2.push((f2[l]-f2[r])|0);if(a===0)anchors.push(v);
  }
 }
 const N=L.length, H=1<<(ell===7?23:22),head=new Int32Array(H),dat=new Uint32Array(N*anchors.length),next=new Uint32Array(dat.length);
 let p=0,hits=0,exact=0,fit=0;const W=[];
 const ok=(u,v)=>B[u]!==B[v]||!(mask[u]&wall[v]);
 const mixed=x=>Math.imul(x^(x>>>16),0x45d9f3b)&(H-1);
 for(const x of anchors)for(let y=x+1;y<N;y++)if(ok(x,y)){
   const t=mixed((h[x]+h[y])|0);next[++p]=head[t];head[t]=p;dat[p]=x*N+y;
 }
 const z=new Int8Array(K);
 for(let w=0;w<N;w++)for(let q=w+1;q<N;q++)if(ok(w,q)){
   const t=(-h[w]-h[q])|0,u=(-h2[w]-h2[q])|0;
   for(let n=head[mixed(t)];n;n=next[n]){
     const a=dat[n],x=Math.floor(a/N),y=a%N;
     if(y>=w||((h[x]+h[y])|0)!==t||((h2[x]+h2[y])|0)!==u)continue;
     if(!ok(x,w)||!ok(x,q)||!ok(y,w)||!ok(y,q))continue;
     hits++;z.fill(0);for(const v of [x,y,w,q]){for(const k of I.cols[L[v]])z[k]++;for(const k of I.cols[R[v]])z[k]--;}
     if(z.some(Boolean))continue;exact++;c.fill(0);for(const v of [x,y,w,q])for(const k of runs[v])c[k]++;
     if(c.some((v,k)=>v>I.desired[k]))continue;fit++;if(W.length<20)W.push([x,y,w,q].map(i=>[L[i],R[i],B[i],mask[i]]));
   }
 }
 return {N,anchors:anchors.length,p,hits,exact,fit,W};
}
undefined
const a=four(I,action([2,3,4]),3);
const b=four(I,action([2,4,3]),7);
const c=solve(I,action([1,3,6]),7);
if(a.N!==7284||a.anchors!==2428||a.p!==8836872||a.hits!==6||a.exact!==6||a.fit!==0||
 b.N!==14532||b.anchors!==2076||b.p!==15060250||b.hits!==0||b.fit!==0||
 c.calls!==14177||c.rows!==4760||c.success||c.limit)throw Error(JSON.stringify({a,b,c}));
console.log(a,b,c);
```
