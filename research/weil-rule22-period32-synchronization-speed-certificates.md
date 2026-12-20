# Reset-clock speed certificates for the Rule 22 tiles

The [period-32 census](https://github.com/eliottcassidy2000/math/blob/93857520164b8981c51f4abcb41a58a189d21883/research/weil-rule22-period32-rotation-quotient-robust-tiles.md) gives a crude one-column-per-32-ticks stability guarantee. Keeping exactly which ticks reset each column yields sharper rational lower bounds on propagation speed, including two materially different short-period families. These are exact speeds of the *certifying clock*, not upper bounds or claims that the actual perturbation front is this slow.

## Marked reset time map

For one tile, let R_j be the bit mask of temporal phases when its two predecessors in column j are both 1. Once those two columns agree forever with the tile, wait for the next member of R_j, then advance one tick. This hits a reset and guarantees that column j agrees forever. Define t_j as this guaranteed time. The times increase, so the larger of the two predecessor deadlines is just t_(j−1). Thus one column gives the monotone integer lift
     
    t ↦ 1+min{r≥t : r mod 32 is in R_j}.

Each such lift commutes with adding 32. Compose over one physical spatial period L, with all time phases lifted using the recorded edge rotations. On the 32 phases the resulting map has a finite orbit, which eventually repeats; count the full integer time advance rather than only its residue. If a cycle takes b ticks over a repeats of the spatial word, the certified speed is aL/b. It is independent of the starting phase: by monotonicity and shift covariance the iterated deadlines from any two starts a period apart remain within 32 ticks. The time needed to stabilize any fixed initial prefix only changes the additive transient.

## Exact clock census

| Spatial period | Certified columns per tick (number of tile orbits) |
|---:|---|
| 62 | 31/304 (3), 31/272 (1) |
| 64 | 1/9 (3), 2/17 (1) |
| 104 | 13/51 (1) |
| 960 | 6/61 (2), 10/91 (2), 30/289 (3), 10/107 (1) |
| 992 | 31/305 (2), 31/337 (1), 31/289 (4), 31/321 (1) |
| 2944 | 92/819 (1) |
| 11440 | 715/4578 (1) |

The 62-column family has a half-turn of the temporal phase after 31 columns, whereas the 64-column family closes with zero phase shift and has no nontrivial rotation along its quotient cycle. This rules out treating the two sets of clocks as simple rotations of the same short spatial template. It does not rule out a more involved construction that produces both, nor show what happens at the next temporal doubling.

The [marked Rule 30 reset seam](https://github.com/eliottcassidy2000/abstract-structures/blob/b365c3ed153218bbf4412aad69f3d8b3d54f5d2e/abstract-concepts/rule30-seven-layer-reset-and-splicing.md) suggests retaining phase rather than charging a whole wait per column; the [period-16 ghost tile](https://github.com/eliottcassidy2000/math/blob/b3fab62783dff1dc50f73ac094467d2fcf050c14/research/nemenyi-rule22-period-sixteen-ghost-tile.md) shows why pruning alternatives does not certify propagation; the [prime stride-three potential](https://github.com/eliottcassidy2000/math/blob/c940dea90a1d865f17b8b82907c47cf2f8a87dba/research/nemenyi-gilbreath-stride-three-weighted-potential-sharp.md) is a different example where the clock is a named phase, not an unmarked count. None implies a result about the Rule 30 stationary center or actual primes.

## Replay

```js
function quotient(cap=1200000){
 const Q=new BigUint64Array(cap),E=new Uint32Array(2*cap),V=new Uint8Array(2*cap),depth=new Uint16Array(cap),O=new Uint8Array(cap),ids=new Map();let n=0,full=0;
 const rot=x=>((x>>>1)|(x<<31))>>>0;
 function add(A,B,d){let a=A,b=B,l=A,r=B,ph=0,j=0;
  do{a=rot(a);b=rot(b);j++;if(a<l||(a===l&&b<r)){l=a;r=b;ph=j;}}while(a!==A||b!==B);
  const k=(BigInt(l)<<32n)|BigInt(r);let id=ids.get(k);
  if(id===undefined){if(n>=cap)throw Error("cap "+n);id=++n;ids.set(k,id);Q[id-1]=k;depth[id-1]=d;O[id-1]=j;full+=j;}
  return [id,ph];
 }
 add(0,0xffffffff,0);
 function run(a,b,h){let z=h,y=0;for(let t=0;t<32;t++){y|=z<<t;z=+(((a>>>t&1)+(b>>>t&1)+z)===1);}return [y>>>0,z];}
 for(let i=0;i<n;i++){
 const a=Number(Q[i]>>32n), b=Number(Q[i]&0xffffffffn),d=depth[i]+1;
 let [y,z]=run(a,b,0);
 if(a&b){if(z)y=run(a,b,1)[0];[E[2*i],V[2*i]]=add(b,y,d);}
 else if(!z){[E[2*i],V[2*i]]=add(b,y,d);[E[2*i+1],V[2*i+1]]=add(b,(~y)>>>0,d);}
 }
 return {Q,E,V,depth,O,n,full};
}
function comps(g){let {n,E}=g;
 const Rhead=new Int32Array(n+2),R=new Uint32Array(2*n);
 for(let i=0;i<2*n;i++)if(E[i])Rhead[E[i]+1]++;
 for(let i=1;i<Rhead.length;i++)Rhead[i]+=Rhead[i-1];
 const f=Rhead.slice();
 for(let i=0;i<2*n;i++)if(E[i])R[f[E[i]]++]=(i>>1)+1;
 let seen=new Uint8Array(n+1),order=new Uint32Array(n),cnt=0,stack=[];
 for(let r=1;r<=n;r++){if(seen[r])continue;stack.push(r<<2);seen[r]=1;
 while(stack.length){let p=stack.at(-1),u=p>>2,j=p&3;if(j===2){stack.pop();order[cnt++]=u;continue;}stack[stack.length-1]++;let w=E[2*(u-1)+j];if(w&&!seen[w]){seen[w]=1;stack.push(w<<2);}}
 }
 seen.fill(0);const C=[];
 for(let y=n-1;y>=0;y--){let r=order[y];if(seen[r])continue;let Q=[r];seen[r]=1;
 for(let j=0;j<Q.length;j++){let u=Q[j];for(let i=Rhead[u];i<Rhead[u+1];i++){let w=R[i];if(!seen[w]){seen[w]=1;Q.push(w);}}}
 if(Q.length!==1||E[2*(r-1)]===r||E[2*(r-1)+1]===r)C.push(Q);
 }
 return C;
}
function describe(g,C){let out=[];for(const c of C){const mark=new Set(c),ec={e:0,ex:0,depth:65535,o:new Set(),dist:0}, row=[];
for(const u of c){ec.o.add(g.O[u-1]);ec.depth=Math.min(ec.depth,g.depth[u-1]);for(let j=0;j<2;j++){const i=(u-1)*2+j,v=g.E[i];if(!v)continue;if(mark.has(v)){ec.e++;ec.dist=(ec.dist+g.V[i])%32;}else ec.ex++;}}
out.push({n:c.length,e:ec.e,ex:ec.ex,depth:ec.depth,o:[...ec.o],rot:ec.dist});}return out;}
function resetRates(g){
 const ret=[], gcd=(a,b)=>b?gcd(b,a%b):a;
 const rr=(x,d)=>d?((x>>>d)|(x<<(32-d)))>>>0:x>>>0;
 for(const C of comps(g)){
  if(!C.every(u=>g.E[2*(u-1)]&&!g.E[2*(u-1)+1]))continue;
  const r=C[0];let u=r,ph=0,w=[];
  do{const i=u-1,k=g.Q[i],a=Number(k>>32n),b=Number(k&0xffffffffn);
     const mask=rr(a&b,ph);if(!mask)throw Error("unforced");w.push(mask);
     ph=(ph-g.V[2*i]+32)&31;u=g.E[2*i];
  }while(u!==r||ph%g.O[u-1]!==0);
  const F=Array.from({length:32},(_,p)=>{let t=p;for(const mask of w){const z=rr(mask,t&31);t+=32-Math.clz32(z&-z);}return t;});
  const speeds=new Set();
  for(let start=0;start<32;start++){const seen=new Map();let t=start,i=0;
    while(!seen.has(t&31)){seen.set(t&31,[t,i++]);t=F[t&31]+t-(t&31);}
    let [s,j]=seen.get(t&31),a=w.length*(i-j),b=t-s,h=gcd(a,b);speeds.add(a/h+"/"+b/h);
  }
  ret.push({L:w.length,rates:[...speeds]});
 }
 return ret;
}
const R=resetRates(quotient()), summary={};
for(const {L,rates} of R){
 if(rates.length!==1)throw Error("phase matters");
 const t=summary[L]??={}, a=rates[0];t[a]=(t[a]??0)+1;
}
if(R.length!==27||summary[62]["31/304"]!==3||summary[64]["1/9"]!==3||
   summary[104]["13/51"]!==1||summary[11440]["715/4578"]!==1)throw Error("counts");
console.log(summary);
```
