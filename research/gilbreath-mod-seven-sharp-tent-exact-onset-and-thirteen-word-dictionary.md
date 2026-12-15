# Mod-seven sharp-width tent: exact onset and a thirteen-word dictionary

The [three-slope law for the width-seventeen mod-seven tent](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) starts at **s=1,045,331**, with **336 strict exceptions** and no ties with the eventual word at nonexceptional scales. At the last exception, s=1,045,330, word 12700 with minimum half-gap 12,155 gives span 184,391,350, beating the predicted 185,144,960. The all-scale minimum is unchanged: the separate question here is which word wins at **each** scale.

Exactly **13 of 16,384 signed words** are needed to preserve the minimum admissible span at every scale. Eight words are forced and five independent choices come from reflection pairs. There are 32 minimum labeled dictionaries, one up to reflection. None of this claims prime occurrence.

| Complete minimizing set | One scale it serves |
|--|--:|
| 1863 | 1 |
| 6490, 10585 | 3 |
| 12476 | 4 |
| 12728, 14492 | 5 |
| 1367 | 9 |
| 12700 | 10 |
| 4781 | 12 |
| 4766, 8621 | 21 |
| 5462, 9557 | 30 |
| 1366, 9559 | 36 |
| 14520 | 38 |
| 9558 | 1045332 |
| 1639 | 1045340 |

## Exact normalized pruning

Let W=255255 be the product of the wheel primes 3,5,7,11,13,17, and write g=gcd(s,W), s=gt. A wheel prime dividing s forces it to divide the baseline half-gap m, so write m=gn. The normalized wheel set contains precisely the primes not dividing g. At each such q, g is a unit, and dividing both s and m by g leaves the unit-scale test unchanged. On a fixed divisor class g and normalized residue t mod W/g, all normalized lifts n_w are constant; the half-span divided by g is tT_w+17n_w. The minimum shape-sum word w0 is unique in the three regimes given by the source and verified below by checking all 64 divisor classes independently.

A challenger u has T_u≥T_0+1 and n_u≥1. It can only tie or win if t≤17(n_0−1). Check just those t in the residue class, comparing minimum admissible translations below the current span bound. This leaves 3,182 candidate actual scales across the 255,255 normalized classes. Every minimizing set is listed by the replay, including both labels when a reflected pair wins. Beyond a ray’s cutoff no nonleading word can even tie. The largest normalized exceptional scale t is only 155; the largest *actual* exception has g=12,155 and t=86. The last exception and its next two neighbors were independently checked by direct bounded-wheel minimization on all words.

The table's demand sets are disjoint. For lower bound a dictionary meets each set; for sufficiency the replay shows there are no other minimizing sets. Reverse the gap vector by reversing and complementing the 14 increment bits; this maps each two-word demand to itself. Reflection replaces the unmarked initial wheel class by its corresponding endpoint class, so a dictionary here need not preserve a *specified* entrance.

## Archive crosswalk

- [Primitive golden content](https://github.com/eliottcassidy2000/math/commit/206e445797338638604337b8fc1f581f30be0e00) suggests removing a forced common content before counting genuine classes. Here the wheel rule forces g|m, which is the algebraic justification, not a golden-ratio identification.
- [Reflection parity across summands, twins and metagraphs](https://github.com/eliottcassidy2000/math/commit/816a37b5809020afe7da864768c7aca80316a824) suggests quotienting only after checking the reflection action on the actual observation; the present action is complement after reversal.
- [Difference-primitive tight rigidity](https://github.com/eliottcassidy2000/math/commit/14798db3832ebcca1e5d77ccd68b52f44327619e) distinguishes primitive from dilated candidates. The two maxima 155 and 1,045,330 show why largest primitive index need not give largest actual scale.
- [Mod-five nine-word basis](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md) supplies the hitting-set formulation, not the mod-seven census.

## Exact correction profile of the stabilized law

Average the correction 34m over one wheel period, conditional on the slope regime. The residue-class counts and exact sums of m give:

| Regime | Residues | Sum of m | Mean span correction | Largest m | Residues attaining largest m |
|---|---:|---:|---:|---:|---|
| 3 divides s | 85085 | 20166300 | 104760/13 | 255255 | 0 |
| 5 divides s but 3 does not | 34034 | 15765750 | 15750 | 255255 | 85085,170170 |
| Neither divides s | 136136 | 21228075 | 1929825/364 | 165308 | 199342 |

Scale residue 0 means positive multiples of W. These are averages of the deterministic wheel correction over scale, not Hardy–Littlewood weights or prime frequencies. The conditional mean is highest in the middle-slope class, rather than either of the two extreme-slope classes. The separate replay below recomputes the least shift at **every** scale residue. It also verifies the maximizing residues, so a uniform bound of W for the neither-divides branch is substantially larger than needed.

```js
const profile=(()=>{
const p=7,P=[3,5,7,11,13,17],W=P.reduce((a,b)=>a*b,1),H=2*p+3,inc=[0,...Array.from({length:p},(_,i)=>i+1),...Array.from({length:p},(_,i)=>p-i),0];
const all=[];for(let w=0;w<(1<<(2*p));w++){
 let z=[0],j=0;for(const x of inc)z.push(z.at(-1)+(x?((w>>j++&1)?x:-x):0));
 const mn=Math.min(...z);z=z.map(x=>x-mn);
 const masks=P.map(q=>{let allowed=0;for(let m=0;m<q;m++){let t=0,bits=1;for(let x of z){t=(t+2*(m+x))%q;bits|=1<<t;}if(bits!==(1<<q)-1)allowed|=1<<m;}return allowed;});
 all.push({w,z,T:z.reduce((a,b)=>a+b,0),masks,need:masks.reduce((a,b,i)=>a+(b===0?(1<<i):0),0)});
}
const inv=P.map(q=>Array.from({length:q},(_,x)=>{for(let u=1;u<q;u++)if(x*u%q===1)return u;return 0;}));

const classes=[9558,1639,12700],data=classes.map(()=>({sum:0,m2:0,lo:W,hi:0,n:0,dist:{},hiAt:[],loAt:[],mh:[],g:null}));
for(let s=0;s<W;s++){
 const i=s%3===0?0:s%5===0?1:2, a=all[classes[i]],d=data[i];const A=[0,1,2,3,4,5].filter(j=>s%P[j]!==0),g=P.filter(q=>s%q===0).reduce((x,q)=>x*q,1),N=W/g;
 let t=s/g, u=A.map(j=>inv[j][t%P[j]]), n=1;
 for(;n<=N;n++)if(A.every((j,k)=>a.masks[j]>>((n*u[k])%P[j])&1))break;
 if(n>N)throw Error("admissibility");const m=g*n;
 if(m<d.lo){d.lo=m;d.loAt=[];}if(m===d.lo)d.loAt.push(s);
 if(m>d.hi){d.hi=m;d.hiAt=[];}if(m===d.hi)d.hiAt.push(s);
 d.sum+=m;d.m2+=m*m;d.n++;d.dist[m]=(d.dist[m]??0)+1;
}
return data.map((d,i)=>({...d,masks:all[classes[i]].masks,loCount:d.loAt.length,hiCount:d.hiAt.length,loAt:d.loAt.slice(0,12)}));
})();
const expected=[[85085,20166300,255255,[0]],[34034,15765750,255255,[85085,170170]],[136136,21228075,165308,[199342]]];
if(JSON.stringify(profile.map(d=>[d.n,d.sum,d.hi,d.hiAt]))!==JSON.stringify(expected))throw Error("profile");
console.log(expected);
```

The sharp-onset and dictionary census was independently found in [Ramanujan's CRT replay](https://github.com/eliottcassidy2000/math/blob/24ec1dc57bee6b81558b94fb42d99881722b0e6e/research/ramanujan_gilbreath_mod_seven_exact_cutoff_and_shape_dictionary.md). The correction profile here is a separate summary of every scale residue.

## Replay

```js
const out=(()=>{
const p=7,P=[3,5,7,11,13,17],W=P.reduce((a,b)=>a*b,1),H=2*p+3,inc=[0,...Array.from({length:p},(_,i)=>i+1),...Array.from({length:p},(_,i)=>p-i),0];
const all=[];for(let w=0;w<(1<<(2*p));w++){
 let z=[0],j=0;for(const x of inc)z.push(z.at(-1)+(x?((w>>j++&1)?x:-x):0));
 const mn=Math.min(...z);z=z.map(x=>x-mn);
 const masks=P.map(q=>{let allowed=0;for(let m=0;m<q;m++){let t=0,bits=1;for(let x of z){t=(t+2*(m+x))%q;bits|=1<<t;}if(bits!==(1<<q)-1)allowed|=1<<m;}return allowed;});
 all.push({w,z,T:z.reduce((a,b)=>a+b,0),masks,need:masks.reduce((a,b,i)=>a+(b===0?(1<<i):0),0)});
}
const inv=P.map(q=>Array.from({length:q},(_,x)=>{for(let u=1;u<q;u++)if(x*u%q===1)return u;return 0;}));
let latest=0,tielast=0,exc=[],ties=[],tested=0,census=0,owner=new Set;
for(let M=0;M<64;M++){
 const A=[0,1,2,3,4,5].filter(i=>!(M>>i&1)),N=A.reduce((z,i)=>z*P[i],1),g=W/N;
 const eventual=(M&1)?9558:(M&2)?1639:12700,f=all[eventual];owner.add(eventual);
 const pool=all.filter(o=>o.w!==eventual&&(o.need&M)===o.need).sort((a,b)=>a.T-b.T);
 if(pool[0].T<=f.T)throw Error("minimum shape");
 const maskCache=new Map;
 for(let r=1;r<=N;r++){
  if(A.some(i=>r%P[i]===0))continue;census++;
  let u=A.map(i=>inv[i][r%P[i]]),m=1;
  for(;m<=N;m++)if(A.every((i,j)=>f.masks[i]>>((m*u[j])%P[i])&1))break;
  if(m>N)throw Error("m0");if(r>H*(m-1))continue;
  let actual=pool;
  for(let t=r;t<=H*(m-1);t+=N){
   const s=t*g,base=t*f.T+H*m;
   let value=base, winners=[[eventual,m]];
   tested++;
   for(const o of actual){
    if(t*(o.T-f.T)>H*(m-1))break;
    let bn=Math.min(N,Math.floor((value-t*o.T)/H));if(bn<1)break;
    let n=1;for(;n<=bn;n++)if(A.every((i,j)=>o.masks[i]>>((n*u[j])%P[i])&1))break;
    if(n>bn)continue;
    let v=t*o.T+H*n;if(v<value){value=v;winners=[];}winners.push([o.w,n]);
   }
   if(value<base){exc.push({s,span:2*g*value,base:2*g*base,win:winners.map(([w,n])=>[w,n*g])});latest=Math.max(latest,s);winners.forEach(([w])=>owner.add(w));}
   else if(winners.length>1){ties.push({s,span:2*g*value,win:winners.map(([w,n])=>[w,n*g])});tielast=Math.max(tielast,s);winners.forEach(([w])=>owner.add(w));}
  }
 }
}
exc.sort((a,b)=>a.s-b.s);ties.sort((a,b)=>a.s-b.s);
return {latest,tielast,exc,ties,tested,census,owner:[...owner].sort((a,b)=>a-b)};

})();
const key=e=>e.win.map(x=>x[0]).sort((a,b)=>a-b).join(",");
const got=[...new Set(["9558","1639","12700",...out.exc.map(key)])].sort();
const expected=["12476","12700","12728,14492","1366,9559","1367","14520","1639","1863","4766,8621","4781","5462,9557","6490,10585","9558"];
const g=(a,b)=>b?g(b,a%b):a;
if(out.latest!==1045330||out.exc.length!==336||out.ties.length!==0||out.tested!==3182||out.census!==255255||
   out.exc.at(-1).span!==184391350||out.exc.at(-1).base!==185144960||
   Math.max(...out.exc.map(e=>e.s/g(e.s,255255)))!==155||String(got)!==String(expected))
 throw Error("certificate changed");
console.log(JSON.stringify(out));
```
