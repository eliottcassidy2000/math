# The external-first 15 ceiling survives every three-fragment residual block

Extends [Hardy's external-first matching obstruction](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/research/hardy-gilbreath-56-site-external-first-matching-exact-15-ceiling.md) on the 56-site graph of eight cube-minus-corner fragments arranged on the cube/prism skeleton with 12 external links. The upper bound applies to any strategy that queries exclusively external links before stopping and then retains an arbitrary residual skeleton whose components have at most three fragments. Internal probes after that point may be interleaved arbitrarily across blocks.

**Theorem: the exact worst guarantee of this policy class at 28 erasures is 15 pairs.** The lower bound is the [existing even-spine strategy](https://github.com/eliottcassidy2000/math/blob/fcb9a40bc87a200e618805d58755c96783e434cf/research/gilbreath-even-cube-port-spine-exact-erasure-law.md), which retains only matched residual blocks. The unrestricted 56-site bracket remains 15–16.

## Adversary and three-fragment upper profiles

As in Hardy, accept all initial external probes free. Let A be their subset. This leaves deg_A(v) lost ports at each cube. A residual skeleton B disjoint from A has singleton, two-fragment, or three-fragment path components (the underlying skeleton is triangle-free). Each path's central fragment has two reserved ports, each end has one, and all other deleted ports can be permuted by cube coordinate symmetry. Let (a,b,c), with b≤1, be the lost-port counts in order.

The exact singleton and joined-pair adaptive profiles S_a(e), D_ab(e) follow the game recurrence in the matched-dumbbell proof. For a triple use the minimum of four adversarial upper bounds:
1. The static cover upper bound: choose at most s available vertices, erase every edge not touching the cover, and then accept every other probe. This allows at most s successes because each accepted pair uses a distinct cover vertex. Enumerate cover subsets on the left side of the bipartite triple; for a prescribed right-side cover cardinality, choose vertices with the largest number of incident edges not yet covered. This minimizes the exact number of erasures needed for a static cap s.
2. Preerase the left bridge (cost at most one), then play singleton a and dumbbell (b,c) with adversarially assigned local budgets.
3. Preerase the right bridge, similarly.
4. Preerase both bridges, then play three singletons.

Thus for e≥2 the fourth bound is the min-convolution S_a*S_b*S_c at e−2; when e≥1 the second and third are S_a*D_bc and D_ab*S_c at e−1. The factor at negative budget is infinity. Preerasing a bridge does not assume its query is forced: if it is never queried, the budget allocated to it is simply unused. The static plan similarly spends at most its preallocated budget regardless of the actual query order. No simultaneous-optimal policy for a triple is assumed.

Convolve all residual component upper profiles over adversarial budget splits, add |A|, maximize over every admissible A,B. There are 4,096 subsets A and 456 possible residual B with components of size≤3 before excluding A∩B. The resulting upper bounds by |A| are
```
14,14,15,15,15,15,15,14,14,13,12,12,12
```
Distribution of best upper caps over A: {12:87,13:638,14:2304,15:1067}. The global restricted upper bound is exactly 15. This rules out a genuinely larger family than external-first matching reductions; keeping a three-fragment path does not suffice. A 16-proof needs either a larger residual component or internal/external interleaving before committing to that decomposition.

## Exact replay (JavaScript)

The local profiles recompute the singleton/dumbbell recurrence from scratch. Every local cap used in the triple stage is an explicitly valid adversarial strategy, not an assertion of the triple's exact minimax profile.

```js
function small(n,a,b){
 let E=[];
 for(let g=0;g<n;g++)for(let u=1;u<8;u++)for(let v=u+1;v<8;v++)if([1,2,4].includes(u^v))E.push((1<<(7*g+u-1))|(1<<(7*g+v-1)));
 if(n===2)E.push(1|(1<<7));
 let V=0,ports=n===1?[1,2,8]:[2,8];for(let i=0;i<a;i++)V|=ports[i];if(n===2)for(let i=0;i<b;i++)V|=ports[i]<<7;
 const X=E.map(w=>E.reduce((s,v,j)=>s|(v&w?1<<j:0),0)),memo=new Map;
 const mask=E.reduce((s,w,i)=>s|((w&V)?0:1<<i),0);
 function f(A,e){if(!A)return 0;let k=A*32+e;if(memo.has(k))return memo.get(k);let ans=0;
 for(let D=A;D;D&=D-1){let h=D&-D,j=31-Math.clz32(h),z=1+f(A&~X[j],e);if(z<=ans)continue;if(e)z=Math.min(z,f(A^h,e-1));ans=Math.max(ans,z)}memo.set(k,ans);return ans}
 return Array.from({length:29},(_,e)=>e>=E.length?0:f(mask,e))
}
let S=Array.from({length:4},(_,a)=>small(1,a,0)),D=Array.from({length:9},(_,i)=>small(2,Math.floor(i/3),i%3));
function pc(x){let n=0;for(;x;x&=x-1)n++;return n}
function staticTriple(a,b,c){
 let E=[];for(let g=0;g<3;g++)for(let u=1;u<8;u++)for(let v=u+1;v<8;v++)if([1,2,4].includes(u^v))E.push([7*g+u-1,7*g+v-1]);
 E.push([0,7],[8,14]);
 let del=new Set;for(let g=0;g<3;g++){let ports=g===1?[3]:[1,3];for(let i=0;i<[a,b,c][g];i++)del.add(7*g+ports[i])}
 E=E.filter(([u,v])=>!del.has(u)&&!del.has(v));
 let L=[],R=[];for(let i=0;i<21;i++)if(!del.has(i)){let g=Math.floor(i/7),u=i%7+1,p=((u^(u>>1)^(u>>2))&1)^(g%2);(p?L:R).push(i)}
 let adj=L.map(u=>R.reduce((s,v,i)=>s|(E.some(([x,y])=>x===u&&y===v||x===v&&y===u)?1<<i:0),0));
 let C=Array(Math.floor((21-del.size)/2)+1).fill(Infinity);
 for(let m=0;m<(1<<L.length);m++){let s=pc(m),arr=R.map((v,i)=>adj.reduce((k,z,j)=>k+((m>>j&1)?0:(z>>i&1)),0)).sort((a,b)=>b-a),tot=arr.reduce((a,b)=>a+b,0);
  for(let k=0;k<=R.length&&s+k<C.length;k++){C[s+k]=Math.min(C[s+k],tot);tot-=arr[k]??0}}
 return Array.from({length:29},(_,e)=>C.findIndex(x=>x<=e))
}
function conv(p,q){return p.map((_,e)=>Math.min(...Array.from({length:e+1},(_,i)=>p[i]+q[e-i])))}
let T={};for(let a=0;a<3;a++)for(let b=0;b<2;b++)for(let c=0;c<3;c++){
 let P=staticTriple(a,b,c),X=conv(S[a],conv(S[b],S[c])),Y=conv(S[a],D[3*b+c]),Z=conv(D[3*a+b],S[c]);
 T[[a,b,c]]=P.map((v,e)=>Math.min(v,e>=2?X[e-2]:Infinity,e>=1?Y[e-1]:Infinity,e>=1?Z[e-1]:Infinity))
}
const E=[[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]];
let parts=[];
for(let b=0;b<4096;b++){
 let adj=Array.from({length:8},()=>[]);for(let i=0;i<12;i++)if(b>>i&1){let[u,v]=E[i];adj[u].push(v);adj[v].push(u)}
 let seen=new Set,cs=[],ok=true;
 for(let i=0;i<8;i++)if(!seen.has(i)){let q=[i];seen.add(i);for(let v of q)for(let w of adj[v])if(!seen.has(w)){seen.add(w);q.push(w)}
  if(q.length>3){ok=false;break}if(q.length===3)q.sort((u,v)=>adj[u].length-adj[v].length);cs.push(q)}
 if(ok)parts.push({b,cs})
}
function costs(p){return Array.from({length:p[0]+1},(_,c)=>{let e=p.findIndex(x=>x<=c);return e<0?Infinity:e})}
S=S.map(costs);D=D.map(costs);for(let k in T)T[k]=costs(T[k]);
let top=Array(13).fill(-1),freq={};
for(let a=0;a<4096;a++){
 let deg=Array(8).fill(0),ac=pc(a);
 for(let i=0;i<12;i++)if(a>>i&1){let[u,v]=E[i];deg[u]++;deg[v]++}
 let opt=0;
 for(let {b,cs} of parts){if(a&b)continue;let d=[0];
  for(let q of cs){let C=q.length===1?S[deg[q[0]]]:q.length===2?D[deg[q[0]]*3+deg[q[1]]]:T[[deg[q[0]],deg[q[2]],deg[q[1]]]];
   let f=Array(d.length+C.length-1).fill(Infinity);for(let i=0;i<d.length;i++)for(let j=0;j<C.length;j++)f[i+j]=Math.min(f[i+j],d[i]+C[j]);d=f}
  let x=d.findIndex(v=>v<=28);if(x<0)throw Error("budget");opt=Math.max(opt,ac+x)}
 top[ac]=Math.max(top[ac],opt);freq[opt]=(freq[opt]||0)+1
}
if(parts.length!==456||top.join()!=="14,14,15,15,15,15,15,14,14,13,12,12,12")throw Error("ceiling");
console.log(top,freq);
```

## Archive crosswalk

- [March irregular IO walk generating function](https://github.com/eliottcassidy2000/math/commit/c3e73712e459869757073991d4c35db3f9b9421d) separates cycle-cover expansions from signed paths; the static cover cap here and adaptive game profile are likewise distinct, and the four-strategy minimum deliberately does not conflate them.
- [July tournament flip-rank shape failure](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) shows a natural cut-based template fails before its information-theoretic limit. Here the 15 ceiling is a strict template obstruction for all three-fragment layouts, not a global 16 impossibility.
- [December Gold graph two-insertion deletion law](https://github.com/eliottcassidy2000/math/commit/3e487c90666b0e0c2e0a1729ab902421574e3394) separates old-point hitting obligations from the extra coupled-pair obligation. In the triple, preerasing one or both named bridges pays an explicit extra unit before convolving the independent block caps. This is a concrete decomposition cost transfer.

The atlas joint-switch-legality card distinguishes named contact legality from local quotas. This is a legal-pair observer game, not a statement about all actual prime windows or the leading Gilbreath wall.
