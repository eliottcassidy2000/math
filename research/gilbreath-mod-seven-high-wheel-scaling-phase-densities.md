# The high wheels act differently on the mod-seven tent's three slope phases

For the [mod-seven admissible optimum](https://github.com/eliottcassidy2000/math/blob/24ec1dc57bee6b81558b94fb42d99881722b0e6e/research/ramanujan_gilbreath_mod_seven_exact_cutoff_and_shape_dictionary.md), let A_p(s) mean that F(ps)=pF(s), with p not dividing s. The exact eventual fractions of wheel residues preserving span are:

| New prime | 3 divides s, slope 78 | 3 does not divide s, 5 divides s, slope 170 | Neither divides s, slope 176 |
|---|---:|---:|---:|
| 7 | 67/195 | 1/6 | 7/22 |
| 11 | 1 | 9/10 | 477/560 |
| 13 | 193/210 | 1 | 1 |
| 17 | 1 | 1 | 1 |

At 17 this is an **all-scale identity**, not just a density-one tail. All thirteen representatives of the minimal all-scale dictionary have a full unit mask at 17. At 13 the opposite behavior to the mod-five tent is visible even in the tail: exactly 17/210 of the coprime residues in the slope-78 phase have strict gain.

## Comparison method and finite overrides

Let P=255255. For any wheel prime p, F(ps)/p is the optimum with the p-wheel removed at s: the target forces its translation to be divisible by p, and dividing the translation and scale by p transports all the other wheels. Thus there is never a cost increase. When p is one of 7,11,13,17 the phase determining the eventual word is the same at s and ps. For that word w, let m_w(s) denote its least translation. The slope cancels; the gain predicted by the eventual rule is
```
34 * (p*m_w(s) - m_w(ps)).
```
This is periodic modulo P. The only scales where its prediction can change are the 336 exceptions of the original span law or those exceptions divided by p when integral. The number of changes in the *value* (not just zero versus nonzero) is 278, 42, 10, 0 respectively for 7,11,13,17. The last changes are at scales 1045330, 201110, and 19635. For the sharp distinction between a first and a repeated scaling step, compare the [mod-five release law](https://github.com/eliottcassidy2000/math/blob/3a8bafda31f29145af3422bcc25a3deaffd69eee/research/gilbreath-repeated-wheel-prime-scaling-exact-constraint-release.md).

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

const W=[1863,12476,1367,12700,4781,14520,9558,1639,6490,12728,4766,5462,1366];
let full={};for(let j=0;j<ps.length;j++)full[ps[j]]=W.filter(w=>A[w].rs[j][1]===(1<<ps[j])-1);
function calc(s,w){let a=A[w],r=ps.map(p=>s%p);if(ps.some((p,j)=>r[j]&&!a.rs[j][r[j]]))return Infinity;let m=1;while(!ps.every((p,j)=>((r[j]?a.rs[j][r[j]]:1)>>(m%p))&1))m++;return 2*s*a.T+34*m;}
let ex=Object.fromEntries(all.map(x=>[x.s,x.base+x.diff]));let F=s=>ex[s]??calc(s,s%3===0?9558:s%5===0?1639:12700);

let tail={};let memo=new Map();
const choose=s=>s%3===0?9558:s%5===0?1639:12700;
const M=(s,w)=>{
const a=A[w],ms=ps.map((p,j)=>s%p?a.rs[j][s%p]:1);
const key=ms.join(",");if(memo.has(key))return memo.get(key);
let m=1;while(!ps.every((p,j)=>(ms[j]>>(m%p))&1))m++;
memo.set(key,m);return m;
};
const E=(p,s)=>{const w=choose(s);return 34*(p*M(s,w)-M(p*s,w));};
for(const p of [7,11,13,17]){
let cnt=[0,0,0],eq=[0,0,0],max=[0,0,0],change=[],bias=0;
for(let s=1;s<=P;s++)if(s%p){let b=s%3===0?0:s%5===0?1:2,D=E(p,s);cnt[b]++;if(!D)eq[b]++;if(D>max[b])max[b]=D;}
for(const s of [...new Set(all.flatMap(e=>[e.s,...(e.s%p===0?[e.s/p]:[])]))].sort((a,b)=>a-b))if(s%p){
const D=p*F(s)-F(p*s),T=E(p,s);if(D!==T)change.push([s,D,T]);bias+=Number(!D)-Number(!T);
}
tail[p]={cnt,eq,max,number:change.length,last:change.at(-1),bias};
}
return {full,tail};
})(); 
const expected=[[25058,4862,37128],[77350,27846,105417],[72182,31416,125664],[80080,32032,128128]];
if (JSON.stringify([7,11,13,17].map(p=>out.tail[p].eq))!==JSON.stringify(expected)
 || String([7,11,13,17].map(p=>out.tail[p].number))!=="278,42,10,0"
 || out.full[17].length!==13)throw Error("mod-seven scaling census mismatch");
```

The structural mechanism is [retaining a whole dictionary rather than a gauge choice](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md). The [Tate scale/shape split](https://github.com/eliottcassidy2000/math/blob/896a066682307bef8a94ff9d77d971ba0f4315be/05-knowledge/results/tate_norm_digit_integral_transfer_20261209.md) and [Lonely Runner Ramanujan-sum divisibility layers](https://github.com/eliottcassidy2000/math/blob/896a066682307bef8a94ff9d77d971ba0f4315be/04-computation/lrc14_census_toeplitz_ramanujan_kps.py) are separate archive analogies for this phase-first comparison. No prime occurrence is asserted.
