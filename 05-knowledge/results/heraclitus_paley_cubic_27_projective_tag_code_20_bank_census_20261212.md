# Adding infinity to the Paley cubic code gives five optimal projective bank types
December 12, 2026. [Weil's tag census](../../research/paley-cubic-source-sink-tag-code.md) found 46,332 fatal six-tag omissions over F₂₇, and [Nemenyi's exact affine bank](nemenyi_paley_cubic_tag27_exact_19_probe_bank_20261212.md) uses 19 finite tags. There is a natural projective lift: choose a root-source convention only up to global reversal and add the tag at infinity. The projective code takes **20** well-chosen tags; its optimal erasure patterns have **five** PGL₂ types rather than the 25 affine types. The scalar tag field here is F₂₇; the source/sink interpretation of finite tags uses root triangles in Paley(27³), not Paley(27).

## Projective code and equivariance

For a monic irreducible cubic f over F_q, homogenize to the binary cubic F(X,Y)=Y³f(X/Y). Include both signs of the word (χ(F(v))) indexed by the q+1 points [v] of P¹(F_q), choosing v=(c,1) at finite c and (1,0) at infinity. This differs from the finite source/sink convention χ(−f(c)) by global sign, already included. Every coordinate is nonzero. There are 13,104 words at q=27, since there are 6,552 distinct finite words before sign reversal and the infinity coordinate distinguishes signs.

A projective linear substitution on binary cubics preserves irreducibility; normalizing the transformed cubic to monic changes the quadratic-character word by at most a global sign. Rescaling each transformed representative vector to the chosen representative of its projective point contributes a coordinate sign depending only on the substitution, because F is homogeneous of odd degree. Hence PGL₂ acts by coordinate permutations **with possible coordinate sign changes** on the code; the induced action on difference and erasure supports is the ordinary permutation action on P¹. We do not assert that PGL₂ preserves the Paley tournament itself.

## Exact results over F₂₇

The minimum distance of the 28-coordinate code is six. Its 58,968 distance-six supports form exactly three PGL₂ orbits of size 19,656: their stabilizers are trivial. Each support comes from exactly two unordered word pairs, which are global complements of one another. The three orbits each contribute 4,212 supports containing infinity, by transitivity and counting support incidences. The other 46,332 are precisely Weil's finite distance-six supports; when infinity is retained the overall sign is known.

The exact census of safe omission sets is:

| Omitted tags | Safe sets | Total sets |
| ---: | ---: | ---: |
| 6 | 317,772 | 376,740 |
| 7 | 306,072 | 1,184,040 |
| 8 | 22,113 | 3,108,105 |
| 9 | 0 | 6,906,900 |

The 22,113 optimal erasure sets have projective orbit sizes 2,457, 2,457, 2,457, 4,914, and 9,828. Exactly 6,318 omit infinity; the remaining 15,795 are Nemenyi's 19-finite-tag banks together with the infinity sign tag. Thus normalizing the sign is not a free probe in the projective problem. One extremal omission set is encoded by the mask 255, using field coordinates in the replay.

## Exhaustiveness

For each pair of different monic cubics enumerate their XOR support and, for opposite orientation, its complement in the 28 coordinates. Complementing both words leaves the support the same, accounting for the multiplicity two. The two signs of one cubic differ everywhere and do not affect any small omission. An omitted set is safe exactly when it contains no difference support. A set of size h is safe iff all its (h−1)-subsets are safe and the whole set is not itself a difference support. This gives the exact layer recurrence in the replay; growing each safe set only at its largest index avoids duplicate enumeration. No safe set at size nine excludes every larger safe set. Orbits use translations by a basis, a dilation by a primitive field element, and inversion, which generate PGL₂ by the fractional-linear decomposition.

```js
const N=27, mask=(1<<28)-1, mod=x=>(x%3+3)%3, V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]),enc=z=>z.reduce((s,x,i)=>s+mod(x)*3**i,0);
const range=n=>Array.from({length:n},(_,i)=>i),add=range(N).map(a=>range(N).map(b=>enc(V[a].map((x,i)=>x+V[b][i]))));
function mul(a,b){const c=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=V[a][i]*V[b][j];for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]-=c[i];}return enc(c.slice(0,3));}
const times=range(N).map(a=>range(N).map(b=>mul(a,b))),sq=new Set(times.slice(1).map((r,i)=>r[i+1])), C=[];
for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let c=0;c<N;c++){
 let m=1<<27,ok=true;for(let x=0;x<N;x++){
  const y=add[times[add[times[add[x][a]][x]][b]][x]][c];
  if(!y){ok=false;break;}if(sq.has(y))m|=1<<x;
 }
 if(ok)C.push(m);
}
const dw=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;};
const W=new Map();let min=28;
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 let z=C[i]^C[j],d=dw(z);if(d>14){z^=mask;d=28-d;}
 if(d<min){W.clear();min=d;}
 if(d===min)W.set(z,(W.get(z)??0)+2);
}
const gens=[1,3,9].map(k=>range(28).map(x=>x===27?x:add[k][x]));
gens.push(range(28).map(x=>x===27?0:x===0?27:times[x].indexOf(1)));
let g=2;for(;;g++){
 let x=g,l=1;while(x!==1){x=times[x][g];l++;}
 if(l===26)break;
}
gens.push(range(28).map(x=>x===27?x:times[g][x]));
const act=(x,p)=>{let y=0;for(let b=x;b;b&=b-1)y|=1<<p[31-Math.clz32(b&-b)];return y;};
const left=new Set(W.keys()),O=[], hist={};for(const v of W.values())hist[v]=(hist[v]??0)+1;
while(left.size){
 const x=left.values().next().value, q=[x];left.delete(x);
 for(const a of q)for(const p of gens){
  const b=act(a,p);if(!W.has(b)||W.get(a)!==W.get(b))throw Error("not invariant");
  if(left.delete(b))q.push(b);
 }
 O.push([Math.min(...q.slice(0,100000)),q.length,W.get(x),q.filter(b=>b>>27&1).length]);
}
console.log({C:C.length,min,supports:W.size,hist,orbits:O,missInfinity:[...W.keys()].filter(x=>x>>27&1).length});
const safeInfo=[];
function dBad(h){
 if(h===6)return W;
 const out=new Set;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
  let z=C[i]^C[j],d=dw(z);
  if(d===h)out.add(z);
  if(28-d===h)out.add(z^mask);
 }
 return out;
}
const choose=(n,k)=>{let b=1;for(let j=1;j<=k;j++)b=b*(n+1-j)/j;return b;};
let Safe=null,top=null;
for(let h=6;h<=14;h++){
 const Bad=dBad(h),cur=new Set;
 const test=z=>{
  if(Bad.has(z))return;
  if(Safe){for(let b=z;b;b&=b-1)if(!Safe.has(z^(b&-b)))return;}
  cur.add(z);
 };
 if(!Safe){const gen=(z,i,k)=>{if(!k){test(z);return;}for(let p=i;p<=28-k;p++)gen(z|1<<p,p+1,k-1);};gen(0,0,h);}
 else for(const z of Safe){for(let i=32-Math.clz32(z);i<28;i++)test(z|1<<i);}
 safeInfo.push([h,Bad.size,cur.size,cur.values().next().value??null,choose(28,h)]);
 Safe=cur;if(cur.size)top=cur;else break;
}
console.log(safeInfo);

const todo=new Set(top), OH={};
while(todo.size){
 const x=todo.values().next().value,q=[x];todo.delete(x);
 for(const a of q)for(const p of gens){
  const b=act(a,p);if(!top.has(b))throw Error("safe-set action");
  if(todo.delete(b))q.push(b);
 }
 OH[q.length]=(OH[q.length]??0)+1;
}
console.log({safeOrbits:OH,topInfinity:[...top].filter(x=>x>>27&1).length});

```
