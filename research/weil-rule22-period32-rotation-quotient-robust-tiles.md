# Rule 22 adds 26 robust tile orbits at temporal period 32

Period sixteen [added no robust tile](https://github.com/eliottcassidy2000/math/blob/dd851a1460bf70cae512f5746068aec27b66eb1a/research/weil-rule22-period-sixteen-only-old-robust-tile.md). The next doubling behaves differently. In the same rooted, moving-left-frame model, the exact period-32 graph adds **26 robust tiles up to time and space translations**, spread over six spatial periods. This advances the finite classification in [the period-eight graph](https://github.com/eliottcassidy2000/math/blob/994af31c22a8119fb237bd41ad10f9316e727689/research/fermat-rule22-period-eight-branching-handles-and-entropy.md); it does not settle infinitude.

| Exact temporal period | Spatial period | Orbits up to time and space shifts |
|---|---:|---:|
| 8 | 104 | 1 (old) |
| 32 | 62 | 4 |
| 32 | 64 | 4 |
| 32 | 960 | 8 |
| 32 | 992 | 8 |
| 32 | 2944 | 1 |
| 32 | 11440 | 1 |

## Rotation quotient with recorded lifts

A state is a pair of completed 32-bit time words. For the next column, whenever both predecessor bits are 1 a reset forces its next bit to 0. If there is a reset, the 32-step return map is constant, with one fixed point; otherwise the map is identity or flip, giving two or zero fixed points, respectively. In the two-choice case the next-column words are complements. A breadth-first search canonicalizes a pair under simultaneous time rotation using the lexicographic minimum and records both the rotation used and the size of the orbit. The root is rotation-fixed, so every state in each reachable orbit is reachable before quotienting. Edges are recorded with multiplicity, even if both choices go to the same orbit. The resulting graph has **530,491** reachable quotient states, corresponding to **16,958,903** unquotiented states.

There are 30 cyclic strongly connected components in the quotient: one branching component of 133,389 states, two simple cycles with exits (lengths 250 and 403), and 27 closed forced cycles. The forced cycles have unique outgoing choices before quotienting too. Each of their columns is reset within at most 32 ticks once its predecessors have synchronized, so perturbations propagate away from the front at positive speed. Conversely a path that remains outside the forced cycles meets infinitely many choices; changing the first divergent column persists at times divisible by 32, whether or not the alternate branch has an infinite periodic continuation. Thus the list of robust tiles is exactly the list of closed forced cycles after lifting, counted up to the prescribed translations.

On a forced quotient cycle of length h, all pair orbits have the same size m. The recorded rotations sum to v mod m (the inverse sign depends only on the convention). The physical spatial period is h·m/gcd(v,m), because returning to a physical pair requires the rotation to act trivially. There are gcd(v,m) distinct physical cycles, permuted transitively by time translation. The old 104-tile has m=8; all new forced cycles have m=32, certifying their exact temporal period. In total there are 231 spatial cycle classes if time shifts are not identified.

Three archive cues: the [Rule 30 reset seam](https://github.com/eliottcassidy2000/abstract-structures/blob/b365c3ed153218bbf4412aad69f3d8b3d54f5d2e/abstract-concepts/rule30-seven-layer-reset-and-splicing.md) separates forcing from a single allowed finite continuation; the [terminal parity rotation graph](https://github.com/eliottcassidy2000/abstract-structures/blob/d8e9d85039c1a6f4354bc2a7727f0fab03dd82e0/abstract-concepts/gilbreath-terminal-bank-flow-polytope.md) motivates retaining the marked shift in each cycle lift; the [Rule 110 periodic left edge](https://github.com/eliottcassidy2000/math/blob/c2057cf7ef35f089b1776ed91aa0064a94929717/research/fermat-rule110-six-rooted-periodic-left-edge-orbits.md) is the contrasting finite-closure case. This is not a result about the Rule 30 stationary center.

## Integer replay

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
const g=quotient(),cc=comps(g),rows=describe(g,cc);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const robust={};let fixedPhase=0;
for(const R of rows)if(R.e===R.n&&R.ex===0){
 if(R.o.length!==1)throw Error("period not preserved");
 const p=R.o[0],g=gcd(p,R.rot), L=R.n*p/g;
 robust[L]=(robust[L]??0)+1;fixedPhase+=g;
}
if(g.n!==530491||g.full!==16958903||cc.length!==30||fixedPhase!==231||
 JSON.stringify(robust)!=='{"62":4,"64":4,"104":1,"960":8,"992":8,"2944":1,"11440":1}')throw Error("classification");
console.log({quotient:g.n,full:g.full,robust,fixedPhase});

```
