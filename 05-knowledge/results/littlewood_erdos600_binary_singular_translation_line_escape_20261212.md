# No binary trap fixed by a singular translation line

**Theorem.** A connected binary triangle-preserving cover of the 81-point affine-polar base admits an old-witness escape whenever its gauge class is fixed by translations along a singular line. This only needs one translation direction; it extends the [two-plane test](https://github.com/eliottcassidy2000/math/blob/cca39ca44397e36d925e8a977cedfc72ca4c32d1/05-knowledge/results/littlewood_erdos600_binary_translation_two_plane_escape_20261212.md), which covers all planes but does not cover all line-invariant classes. The remaining translation-line type is nonsingular. General binary escape and Erdős #600 remain open.

On the base $Q(a,b,c,d)=ab+c^2+d^2$ over $\mathbb F_3$, all singular lines are equivalent under linear isometries. Indeed two nonparallel singular vectors have nonsingular difference, since otherwise the old edge between them would have common neighbors 0 and their sum; reflection in that difference matches them. Reversal is handled by negation. Use the line $H=\{0,1,2\}$ with ternary coordinate encoding, the $a$-axis.

Averaging over these three translations preserves the binary gauge class and produces an invariant representative. Averaging any relating gauge makes it invariant too. The same quotient chart as for the translation plane now has 27 starts, 270 initial bits, the old triangle equations, and a quotient-tree gauge. The remaining dimension is **136**. Across the 30 gap directions and 27 starts, each five-bit route-difference word must be either zero or weight three in a trap.

The recursion in the two-plane proof works here with one extra propagation rule. At a gap, first intersect the affine image of its five linear reads with the eleven trap patterns. If a linear form of those five bits is constant across every surviving pattern, impose that relation on the global class equations whenever it is new. This is exact: a genuine trap in the current affine node would have to satisfy it. Branch only on consistent patterns when nothing is forced. The replay reaches **13,215** nodes (including **270** dead nodes), a single zero leaf, and no nonzero terminal space. The higher cap in the replay is not reached. The same code may be used for the other class of translation line, but this note proves nothing about that case.

For context, the two nonzero norm values give equivalent nonsingular lines under the similitude $(a,b,c,d)\mapsto(a,-b,c+d,c-d)$, which multiplies $Q$ by $-1$ and preserves the graph. Thus only one additional geometry remains among one-dimensional translation stabilizers.

## Exact replay

```js
const geometry = ()=>{
const N=81,V=Array.from({length:N},(_,i)=>[1,3,9,27].map(j=>Math.floor(i/j)%3)), m=x=>(x%3+3)%3, en=a=>a.reduce((x,z,i)=>x+m(z)*3**i,0), add=(i,j)=>en(V[i].map((x,k)=>x+V[j][k])), neg=i=>en(V[i].map(x=>-x)), sub=(i,j)=>add(i,neg(j)), Q=([a,b,c,d])=>m(a*b+c*c+d*d), n=i=>Q(V[i]), dot=(i,j)=>m(V[i].reduce((z,x,k)=>z+x*V[j][k],0)), pair=(i,j)=>m(n(add(i,j))-n(i)-n(j)), scale=(i,s)=>s===0?0:s===1?i:neg(i);
const geom={N,V,m,en,add,neg,sub,n,dot,pair,scale};
const planes=new Map();for(let i=1;i<N;i++)for(let j=i+1;j<N;j++){if(j===neg(i))continue;const H=[0,i,neg(i),j,neg(j),add(i,j),sub(i,j),sub(j,i),neg(add(i,j))].sort((x,y)=>x-y);const key=H.join();if(!planes.has(key))planes.set(key,H);}
const refl=V.flatMap((_,i)=>n(i)?[V.map((_,x)=>sub(x,scale(i,m(pair(x,i)*n(i)))))]:[]);
let todo=new Map(planes), reps=[];for(const [key,H] of todo){const orb=[H];todo.delete(key);for(const s of orb)for(const r of refl){const t=s.map(v=>r[v]).sort((x,y)=>x-y),key=t.join();if(todo.delete(key))orb.push(t);}reps.push({H,count:orb.length,norm:[0,1,2].map(q=>H.filter(i=>n(i)===q).length)});}
return {geom,reps};
};
const instance = ({geom,reps},H)=>{
const {N,V,add,neg,sub,n}=geom,G=V.map((_,i)=>V.map((_,j)=>i!==j&&n(sub(i,j))===0)), U=V.flatMap((_,i)=>G[0][i]&&i<neg(i)?[i]:[]), W=V.flatMap((_,i)=>i&&i<neg(i)&&!G[0][i]?[i]:[]), rep=V.map((_,i)=>Math.min(...H.map(h=>add(i,h)))), R=[...new Set(rep)], m=U.length*R.length, keys=R.map((_,i)=>i), one=1n<<BigInt(m), bits=Array.from({length:m},(_,i)=>1n<<BigInt(i));
const vb=(u,x)=>{const j=U.indexOf(u);return j>=0?bits[R.length*j+R.indexOf(rep[x])]:vb(neg(u),add(x,u));};
const P=new Map(), initial=[], rows=[];let seen=new Set([0]), queue=[0];
for(const x of queue)for(let u=0;u<N;u++)if(G[0][u]){const y=rep[add(x,u)];if(seen.has(y))continue;queue.push(y);seen.add(y);initial.push(vb(u,x));}
for(const u of U)for(const x of R)initial.push(vb(u,x)^vb(u,add(x,u))^vb(u,add(x,add(u,u))));
for(const w of W){const route=V.flatMap((_,u)=>G[0][u]&&G[0][sub(w,u)]?[u]:[]);for(const x of R){const z=route.map(u=>vb(u,x)^vb(sub(w,u),add(x,u)));rows.push({w,x,mask:z.slice(1).map(q=>q^z[0])});}}
return {one,initial,rows,m};
};
const solve = (ins,cap=1e6)=>{
const {m,one,initial,rows}=ins, varmask=one-1n, P=new Map(), bitcount=i=>i.toString(2).replace(/0/g,"").length,allowed=Array.from({length:32},(_,i)=>i).filter(i=>i===0||bitcount(i)===3);
function add(z){for(let w=z&varmask;w;w=z&varmask){const b=w&-w,p=P.get(b);if(p)z^=p;else{P.set(b,z);return b;}}return z===0n?0n:one;}
function red(z){let w=z&varmask;while(w){const b=w&-w,p=P.get(b);if(p){z^=p;w=(z&varmask)&~(b-1n);}else w^=b;}return z;}
for(const z of initial)if(add(z)===one)throw Error("initial inconsistent");
const memo=rows.map(o=>o.mask.map(red));
let nodes=0,dead=0,sol=null,zeros=0,capReached=false;
function select(){
let best=null,bscore=1e9;
for(let j=0;j<memo.length;j++){
const t=memo[j], b=[], d=[];let rank=0;
for(let k=0;k<5;k++){let z=red(t[k]),aux=1<<k;
for(const item of b)if(z&item[0]){z^=item[1];aux^=item[2];}
const v=z&varmask;
if(v){b.push([v&-v,z,aux]);rank++;}
else d.push([aux,z===one]);}
if(!d.length){if(bscore>2.51){best={j,a:allowed};bscore=2.51}continue;}
const a=allowed.filter(x=>d.every(([p,v])=>((0x6996>>(((p&x)^((p&x)>>4))&15))&1)===+v));
if(!a.length)return false;
if(a.length===1 && rank)return {j,a};
if(d.length && rank && a.length<2**rank){const odd=x=>((0x6996>>((x^(x>>4))&15))&1);for(let v=1;v<32;v++){const c=odd(v&a[0]);if(!a.every(y=>odd(v&y)===c))continue;let z=c?one:0n;for(let i=0;i<5;i++)if(v>>i&1)z^=t[i];z=red(z);if(z&varmask)return {forced:z};}}
if(rank&&a.length<2**rank){const score=(a.length-1)/(rank+.01);if(score<bscore){bscore=score;best={j,a};}}
}return best;
}
function walk(){
nodes++;const b=select();
if(nodes>cap){capReached=true;return true;}
if(!b){if(b===false){dead++;return false;}
if(P.size!==m){ // remaining directions are genuinely unconstrained
 const probe=Array.from(P.values()).some(x=>x&one);
 if(probe||P.size<m){sol=[...P].map(x=>x.map(y=>y.toString()));return true;}
}
if([...P.values()].some(x=>x&one)){sol=[...P].map(x=>x.map(y=>y.toString()));return true;}
zeros++;return false;}
if(b.forced){const p=add(b.forced);if(!p||p===one)throw Error('bad forced row');const r=walk();P.delete(p);return r;}
for(const a of b.a){const added=[];let ok=true;for(let k=0;k<5;k++){const p=add(memo[b.j][k]^(a>>k&1?one:0n));if(p===one){ok=false;break;}if(p)added.push(p);}if(ok&&walk())return true;for(const p of added)P.delete(p);}
return false;}
walk();return {nodes,dead,sol,zeros,capReached};
};
const g=geometry(), h=instance(g,[0,1,2]);
const result=solve(h,40000);
console.log(result);
if(result.nodes!==13215 || result.dead!==270 || result.zeros!==1 || result.capReached || result.sol)
  throw Error("singular-line trap check");
```
