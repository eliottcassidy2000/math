# Nineteen physical anchors: full CRT consistency still forces modulus 1389

[Shannon's one-erasure site/modulus frontier](shannon-gilbreath-hundred-panels-site-modulus-erasure-frontier.md) uses individual compositeness-veto masks. Those masks give an upper bound in the richer phase observer but are not, by themselves, an exact lower-bound test: two sites can reject a candidate even though each separately passes, if they nominate different starting phases for the same prime. The [earlier indexed-anchor test](hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md) retains this pair obstruction. Combining both tests, the **19-site minimum ceiling is still 1389**, and there are exactly **eight reduced or sixteen literal optimal banks on the overlapping component**. The exhaustive full-modulus check below allows all prime powers as well as factors of two.

These are banks of three distinct physical sites with odd squarefree moduli, dropping redundant factors of 2 and prime powers. The three sites are forced. Their moduli can be chosen independently as follows:
```
435679 : 799, 893, 1241, 1387
435733 : 527, 589
435763 : 1389
```
Other components keep two distinct anchors per isolated panel, as in [Weil's bank](weil-gilbreath-hundred-panels-one-erased-physical-anchor.md). The eight-bank count concerns only the two-panel overlap, not the isolated panels.

## Exact test and replay

Use the unresolved panels from Hardy's replay (stop before its line defining split and set `data=unresolved`). A wrong tape is specified by its offsets z. At a named site x of that panel, a factor p of the modulus requests phase x−z_i mod p. It rejects on its own iff that phase returns a zero at some offset. Two reports can also reject if they share a factor p and request distinct phases for that panel. If neither obstruction occurs, there is a phase for every requested prime and every other prime remains admissible by assumption; CRT supplies every finite joint phase. A single higher-power phase can always be lifted from its residue modulo p, but different reports with the same prime might conflict at a higher power even if they agree modulo p. **Accordingly, the exact lower bound stated here is for the reduced odd-squarefree catalog:** one must not automatically reduce a genuine higher-power phase report to its radical when testing cross-site consistency.

Build a graph whose vertices are reduced (site, modulus) reports. Join different physical sites when their two reports together reject all 146 rivals. A three-site bank survives loss of any site iff it is a triangle. The test includes same-prime phase conflicts in every edge and examines all triangles up to its cap.
```js

const split=data.filter(v=>v.p===435817||v.p===435859);
const R=split.flatMap(({C,bad})=>bad.map(z=>({C,z})));
const X=[...new Set(split.flatMap(v=>v.C))].sort((a,b)=>a-b);
const FULL=(1n<<BigInt(R.length))-1n;
function run(cap){
 const ps=[];for(let p=3;p<=cap;p+=2)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const F=new Map(ps.map(p=>[p,X.map(x=>R.map(({C,z})=>{let j=C.indexOf(x);return j<0?-1:((x-z[j])%p+p)%p;}))]));
 const mod=[];
 for(let m=3;m<=cap;m+=2){let f=ps.filter(p=>m%p===0);if(f.reduce((a,p)=>a*p,1)===m)mod.push([m,f]);}
 const A=X.map((x,i)=>mod.map(([m,f])=>({m,f,s:f.reduce((a,p)=>a|F.get(p)[i].reduce((b,u,k)=>u>=0&&R[k].z.some(v=>(u+v)%p===0)?b|(1n<<BigInt(k)):b,0n),0n)})));
 const variants=[], types=[];
 for(let i=0;i<X.length;i++)for(let a of A[i]){types.push({i,...a});variants.push(new Set());}
 const win=[];let best=cap+1;
 for(let j=0;j<X.length;j++)for(let i=0;i<j;i++){
  const C=new Map();
  for(let p of ps){let a=F.get(p)[i],b=F.get(p)[j],m=0n;for(let k=0;k<R.length;k++)if(a[k]>=0&&b[k]>=0&&a[k]!==b[k])m|=1n<<BigInt(k);if(m)C.set(p,m);}
  const M=mod.length;
  for(let ia=0;ia<M;ia++)for(let ja=0;ja<M;ja++){
   let a=A[i][ia],b=A[j][ja];if(Math.max(a.m,b.m)>best)continue;
   let v=a.s|b.s;for(let p of a.f)if(b.m%p===0)v|=C.get(p)??0n;
   if(v!==FULL)continue;
   const p=i*M+ia,q=j*M+ja;
   const [s,t]=variants[p].size<variants[q].size?[p,q]:[q,p];
   for(let k of variants[s])if(variants[t].has(k)){
    let trio=[types[p],types[q],types[k]],c=Math.max(...trio.map(x=>x.m));if(c>best)continue;
    if(c<best){best=c;win.length=0;}win.push(trio.map(x=>[X[x.i],x.m]).sort((a,b)=>a[0]-b[0]));
   }
   variants[p].add(q);variants[q].add(p);
  }
 }
 return {cap,best,win:[...new Map(win.map(x=>[JSON.stringify(x),x])).values()],edgeCount:variants.reduce((a,x)=>a+x.size,0)/2};
}
const result=run(1389);
if(result.best!==1389||result.win.length!==8)throw Error('frontier changed');
console.log(result.win);
```

The archive's [frieze cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) keeps overlap compatibility; here it contributes an entire pair mask. The [Gilbreath protection hypergraph](gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) gives a different graph because erasing a veto does not erase a phase value. The [Frobenius coset block chain](gauss-frobenius-tower-coset-action-block-chain.md) similarly distinguishes levels from the exact pair colors. None of these converts finite admissibility into prime adjacency.

## Full integer moduli, without squarefree reduction

The same cutoff survives when the reports give the entire residue modulo any integer, not just its reduction modulo each prime. In the consistency mask for sites x,y and a named tape, add the rival iff

    (x−z_i) − (y−z_j) is nonzero modulo gcd(m_x,m_y).

This is both necessary and sufficient by generalized CRT; if a site lies outside the panel it contributes no difference test. The full enumeration finds exactly sixteen banks. In addition to the reduced choices, 435733 may use 1054 or 1178, doubling its two odd options. The other two menus do not change. The factor of two does not contribute new separating information on those banks. No extra bank comes from a higher prime power.

The speedup in the replay uses a named rival whose only offset displacement is at 435679. On a candidate pair with equal displacement for this rival, at least one report must alone veto it. This removes pairs without making any independence assumption for any other tape. As above, start with `data=unresolved` from Hardy's exact fixtures.

```js
const result = (function(data,cap){
const H=data.filter(v=>v.p===435817||v.p===435859);
const R=H.flatMap(({C,bad})=>bad.map(z=>({C,z})));
const X=[...new Set(H.flatMap(v=>v.C))].sort((a,b)=>a-b),P=[];
for(let p=3;p<=cap;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const full=(1n<<146n)-1n; const mods=Array.from({length:cap-1},(_,i)=>i+2), gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const G=Array.from({length:cap+1},(_,a)=>Uint16Array.from({length:cap+1},(_,b)=>gcd(a,b)));
const Pow=R.map((_,i)=>1n<<BigInt(i)), al=X.map(x=>R.map(({C,z})=>{let i=C.indexOf(x);return i<0?null:x-z[i];}));
const V=al.map(u=>{let solo=Array(cap+1).fill(0n);for(let p of P){let b=0n;for(let k=0;k<R.length;k++)if(u[k]!==null&&R[k].z.some(t=>(u[k]+t)%p===0))b|=Pow[k];if(b)for(let m=p;m<=cap;m+=p)solo[m]|=b;}return solo;});
const special1=[0];for(let w of [2,3,1,3,3,5,13,2,7,2,3,1,2,4,11,13,11,1,3,6,6,3,5,19])special1.push(special1.at(-1)+2*w);
const q=R.findIndex(({z})=>z.join()===special1.join());if(q<0)throw Error("pivot");
const adj=new Map(),win=new Map();let top=cap;
const ed=(i,m)=>i*(cap+1)+m;
function edge(a,b){
 if(!adj.has(a))adj.set(a,new Set());if(!adj.has(b))adj.set(b,new Set());
 const A=adj.get(a),B=adj.get(b),[F,J]=A.size<B.size?[A,B]:[B,A];
 for(let c of F)if(J.has(c)){
  const ar=[a,b,c].sort((x,y)=>x-y).map(k=>[X[Math.floor(k/(cap+1))],k%(cap+1)]);
  const v=Math.max(...ar.map(a=>a[1]));if(v>top)continue;if(v<top){top=v;win.clear();}win.set(JSON.stringify(ar),ar);
 }
 A.add(b);B.add(a);
}
for(let j=0;j<X.length;j++)for(let i=0;i<j;i++){
 const diff=R.map((_,k)=>al[i][k]===null||al[j][k]===null?0:al[i][k]-al[j][k]);
 const F=Array(cap+1).fill(0n);
 for(let k=0;k<R.length;k++)if(diff[k])for(let g=2;g<=cap;g++)if(diff[k]%g!==0)F[g]|=Pow[k];
 if(!diff[q]){
  const ml=mods.filter(m=>V[i][m]&Pow[q]),mr=mods.filter(m=>V[j][m]&Pow[q]);
  for(let a of ml)for(let b=2;a<=top&&b<=top;b++)if((V[i][a]|V[j][b]|F[G[a][b]])===full)edge(ed(i,a),ed(j,b));
  for(let b of mr)for(let a=2;b<=top&&a<=top;a++)if(!(V[i][a]&Pow[q])&&(V[i][a]|V[j][b]|F[G[a][b]])===full)edge(ed(i,a),ed(j,b));
 }else{
  const df=diff[q],L=mods.map(m=>+(Boolean(V[i][m]&Pow[q]))),M=mods.map(m=>+(Boolean(V[j][m]&Pow[q])));
  for(let a=2;a<=top;a++)for(let b=2;b<=top;b++){let g=G[a][b];if((L[a-2]||M[b-2]||df%g!==0)&&(V[i][a]|V[j][b]|F[g])===full)edge(ed(i,a),ed(j,b));}
 }
}
return {top,win:[...win.values()]};
})(data,1389);
if(result.top!==1389||result.win.length!==16)throw Error("full modulus optimum");
console.log(result.win);
```
