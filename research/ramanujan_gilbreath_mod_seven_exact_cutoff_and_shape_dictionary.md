# Mod-seven tent: sharp cutoff and thirteen-word dictionary

The [three-slope result](https://github.com/eliottcassidy2000/math/blob/3f32b9025ba66b1e198240336e0b0d9e7635b604/research/ramanujan_gilbreath_prime_seven_tent_three_scale_slopes.md) gives the mod-seven width-sharp tent's eventual span formulas. The **least stabilization scale is 1,045,331**, after **336 strict exceptions** and no other word tying the eventual word for the optimum. (Nonoptimal ties are not excluded.) At the last exception, \(s=1,045,330\), word 12700 with shift 12,155 gives span 184,391,350. The eventual word 1639 with shift 218,790 would give 185,144,960.

Exactly **13 of the 16,384** signed shapes are needed to reproduce the admissible optimum at every scale. Eight are mandatory and the other five slots are independent reflection choices. Thus there are 32 minimum labeled dictionaries, and one up to choosing reflection representatives. As in the [nine-word mod-five atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md), a dictionary is a hitting set of complete minimizer sets, not a count of wheel masks.

| Scale | Complete set of optimal words |
|---:|---|
| 1 | 1863 |
| 4 | 12476 |
| 9 | 1367 |
| 10 | 12700 |
| 12 | 4781 |
| 38 | 14520 |
| 1,045,335 | 9558 |
| 1,045,345 | 1639 |
| 3 | 6490, 10585 |
| 5 | 12728, 14492 |
| 21 | 4766, 8621 |
| 30 | 5462, 9557 |
| 36 | 1366, 9559 |

The thirteen disjoint sets prove necessity. For sufficiency the replay below finds just these sets across all scales. The independently reported [minimum-span pair](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) is the reflection pair in the row for scale 3.

## Why the replay covers infinitely many scales

Let \(P=255255\), \(g=\gcd(s,P)\), \(Q=P/g\), and \(s=gn\). All admissible shifts obey \(m=gu\): every wheel prime dividing \(s\) forces that prime to divide \(m\). On wheels dividing \(Q\), the normalized shift is \(u/n\), so for each \(n\bmod Q\) (coprime to \(Q\)) the least positive \(u\) is fixed for each shape. Its span is \(2g(nT+17u)\), where \(T\) is the shape sum.

Within a normalized residue class with least positive representative \(r\), the eventual word has parameters \(T_0,u_0\). Every other admissible word has \(\Delta=T-T_0>0\). A challenger can tie or win only if
\[
u\le u_0-\lceil r\Delta/17\rceil,\qquad
n\le\lfloor 17(u_0-u)/\Delta\rfloor.
\]
Only 2,830 of the 255,255 normalized residue classes pass the loose test \(r\le17(u_0-1)\). Within them the first inequality bounds how far to search for the challenger's shift and the second says exactly how far to follow its scale ray. The code retains all equal-cost challengers. No plateau has been assumed by scanning a large but finite range without a stopping proof.

## Exact replay

```js
const out=(()=>{
const ps=[3,5,7,11,13,17],P=255255,d=7,N=2*d+3;
let inc=Array.from({length:d+1},(_,i)=>i);inc.push(...[...inc].reverse());
const A=Array.from({length:2**(2*d)},(_,w)=>{
 let z=[0],i=0;
 for(let a of inc)z.push(z.at(-1)+(a?((w>>i++&1)?a:-a):0));
 let mn=Math.min(...z);z=z.map(a=>a-mn);
 let masks=ps.map(q=>{
  let mask=0;
  for(let u=0;u<q;u++){
   let R=1,t=0;for(let a of z){t=(t+2*(u+a))%q;R|=1<<t;}
   if(R!==(1<<q)-1)mask|=1<<u;
  }
  return mask;
 });
 let rs=ps.map((p,j)=>Array.from({length:p},(_,s)=>{
  let flags=0; for(let b=0;b<p;b++)if(masks[j]>>b&1)flags|=1<<(s*b%p);
  return flags;
 }));
 return {T:z.reduce((x,y)=>x+y),rs,w};
});
let last=0,lastTie=0,all=[],evidence={},active=0,visited=0,normalize={};
for(let gg=0;gg<1<<ps.length;gg++){
 let js=ps.map((p,j)=>gg>>j&1?-1:j).filter(j=>j>=0), Q=js.reduce((a,j)=>a*ps[j],1),g=P/Q;
 let w=gg&1?9558:gg&2?1639:12700, b=A[w],T0=b.T;
 let alt=A.filter(a=>a.w!==w&&js.every(j=>a.rs[j][1])).sort((a,b)=>a.T-b.T);
 if(alt.length&&alt[0].T<=T0)throw Error("not unique");
 for(let r=1;r<=Q;r++){
  if(!js.every(j=>r%ps[j]))continue;
  visited++;
  let n0=1;
  let rem=js.map(j=>r%ps[j]), passes=(a,u)=>js.every((j,i)=>a.rs[j][rem[i]]>>(u%ps[j])&1);
  while(!passes(b,n0)&&n0<=Q)n0++;
  if(n0>Q)throw Error("no shift");
  if(r>N*(n0-1))continue;
  active++;
  let candidates=new Map;
  for(let a of alt){
   let Δ=a.T-T0, top=n0-Math.ceil(r*Δ/N);
   if(top<=0)break;
   let u=1;while(u<=top&&!passes(a,u))u++;
   if(u>top)continue;
   let max=Math.floor(N*(n0-u)/Δ);
   for(let n=r;n<=max;n+=Q){
    let s=g*n, diff=2*g*(n*Δ+N*(u-n0)), old=candidates.get(s);
    if(!old||diff<old.diff)candidates.set(s,{s,diff,vs:[a.w],u:u*g,w,m0:g*n0,base:2*g*(n*T0+N*n0)});
    else if(diff===old.diff)old.vs.push(a.w);
   }
  }
  for(let e of candidates.values()){
   if(e.diff<0){last=Math.max(last,e.s);all.push(e);}
   else {lastTie=Math.max(lastTie,e.s);all.push({...e,vs:[...e.vs,w].sort((a,b)=>a-b)});}
  }
 }
}
all.sort((a,b)=>a.s-b.s);
let sets={};for(let e of all){let k=e.vs.join(",");(sets[k]??=[]).push(e.s);}
return {last,lastTie,strict:all.filter(e=>e.diff<0).length,ties:all.filter(e=>e.diff===0).length,active,visited,lastFive:all.slice(-5),sets,all};
})();
const expect=["1367","1863","4781","12476","12700","14520",
             "6490,10585","12728,14492","4766,8621","5462,9557","1366,9559"].sort();
if(out.last!==1045330 || out.lastTie!==0 || out.strict!==336 || out.ties!==0 ||
   out.active!==2830 || out.visited!==255255 ||
   Object.keys(out.sets).sort().join(";")!==expect.join(";")) throw Error("census");
const z=out.all.at(-1);
if(z.base+z.diff!==184391350 || z.u!==12155 || z.vs.join()!=="12700") throw Error("last");
console.log(out.last+1,out.strict,out.sets);

```

This is an exact wheel-admissibility envelope for the fixed tent family, not a statement that its minimizing shapes occur on consecutive primes.