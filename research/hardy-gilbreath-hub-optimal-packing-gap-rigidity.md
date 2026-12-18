# The two optimal hub densities have unique periodic gap words

The [exact packing densities](https://github.com/eliottcassidy2000/math/blob/9c49adda362c61a793c15657eff560b747bae533/research/gilbreath-hub-exact-depth-eight-nine-packing-densities.md) are 3/8 and 5/14. At equality their *passing-start gap patterns* are rigid: for any optimal periodic physical tape, the gaps are repetitions, up to rotation, of

| Depth | Unique optimal cyclic gap word | Span in returns |
|---:|---|---:|
| 8 | 224233 | 16 |
| 9 | 22325 | 14 |

The physical return labels need not be unique. More generally there is a quantitative defect bound, not just a statement about periodic equality.

## Two additional exclusions at each depth

The earlier upper proof uses a finite suffix automaton and an integer potential h with v−ug≤h(next)−h(current), for (u,v)=(3,8) or (5,14). Its original zero-slack graph has four or five simple cycles; most are not realizable. Exact prime-box intersections rule out just two more physical gap factors at each depth:

    depth 8: 2224, 3233
    depth 9: 243232, 5232.

Retain these in the forbidden list and refine the states to record the new suffixes. Project each refined state to the longest suffix in the old state list; this projection commutes with allowed gap transitions. The old potential therefore remains valid. After this refinement, its zero-slack graph has just one simple cycle, as listed above. The exact earlier witnesses attain it. This proves periodic gap rigidity: in a periodic equality every transition has zero slack, and a closed zero-slack walk must repeat the unique simple cycle. Capping very large gaps at the window depth for the automaton does not affect this argument, because the actual large gaps have strictly positive slack.

## Finite defect estimate

Take any stretch of n consecutive passing-start gaps with total length L. Let Δ=uL−vn+max h, using max h=9 at depth 8 or 11 at depth 9. The sum of true nonnegative integer slacks is at most Δ by telescoping the first potential. There are at most Δ positive-slack edges. The replay verifies a second integer potential on the zero-slack graph, charging one for each edge *off* the unique cycle and zero on it. Its range is at most b, with b=10 at depth 8 and b=12 at depth 9. Thus any zero-slack stretch has at most b off-cycle edges. Altogether at most (b+1)Δ+b edges in the whole interval are not zero-slack cycle edges. The remaining maximal stretches are segments of the periodic gap word. In particular, along intervals approaching optimal density, the proportion of off-pattern edges tends to zero. This does not assert that a nonperiodic tape of optimal upper density has only finitely many defects.

## Replay

Regenerate `blocks` with the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Load `prepare` and `witness` from the [full-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md), replacing its trailing checks with these. The new exclusion checks reject a search-cap return rather than interpreting it as failure. The two potentials and all their comparisons are integer. This remains a statement about the reselected wheel banks, not actual consecutive-prime runs.

```js
const certs=[{"m":8,"u":3,"v":8,"F":["22222","2233","3222","2322","2422","234","2323","5222","324"],"h":[0,2,4,6,8,7,4,6,8,5,9,4,6,2,4,6],"words":[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25],"starts":[0,2,4,8,10,13]},{"m":9,"u":5,"v":14,"F":["222","42","22322","3223","23233","2332","3322","23232","32322","33323","4322"],"h":[0,4,8,5,7,11,0,4,11,3,7,10,6,3,7,7,11,5,9,4,8],"words":[47,102,41,66,3,65,75,38,30,41,102,15,71,3],"starts":[0,2,4,7,9]}];
const B0=[3,3,2,2,3], cache=new Map();
function fit(m,G,per=0,cap=2e5){
 let X=cache.get(m);if(!X){X=prepare(blocks,m);cache.set(m,X);}
 const S=[0];for(const a of G)S.push(S.at(-1)+a);
 const n=per||S.at(-1)+m;
 const whole=Array.from({length:5*n},(_,i)=>BigInt((1<<B0[i%5])-1)<<BigInt(3*i)).reduce((s,x)=>s|x,0n);
 const anchor=Array.from({length:5*n},(_,i)=>1n<<BigInt(3*i)).reduce((s,x)=>s|x,0n);
 const nz=h=>h&&((h|(h>>1n)|(h>>2n))&anchor)===anchor;
 const all=[];
 for(let t=0;t<S.length-(per?1:0);t++){
  const s=S[t];if(per&&s>=per)throw Error("wrap");
  const J=Array.from({length:m*5},(_,i)=>BigInt(3*((s*5+i)%(5*n))));
  const outside=whole&~J.reduce((s,j)=>s|(7n<<j),0n);
  for(const [p,H] of X.banks){const C=[];for(const h of H){let v=outside;for(let k=0;k<J.length;k++)v|=((h>>BigInt(3*k))&7n)<<J[k];C.push(v);}all.push([p+10000*t,C]);}
 }
 const v=witness({banks:all,whole,nz},cap);return v;
}
function graph(m,F0,F,h,u,v){
 const states=F=>[...new Set(["",...F.flatMap(w=>Array.from({length:w.length-1},(_,i)=>w.slice(0,i+1)))])];
 const P=states(F0),S=states(F);
 const ind=(s,A)=>A.reduce((j,x,i)=>x.length>A[j].length&&s.endsWith(x)?i:j,0);
 const M0=S.map(s=>ind(s,P)), E=S.map(()=>[]);
 for(let i=0;i<S.length;i++)for(let g=2;g<=m;g++){
  const w=S[i]+g;if(F.some(f=>w.endsWith(f)))continue;
  const j=ind(w,S);
  if(v-u*g===h[M0[j]]-h[M0[i]])E[i].push([j,g]);
 }
 const C=[];function dfs(s,i,U,D){for(const [j,g] of E[i]){
  if(j===s)C.push({g:[...D,g].join(""),I:U});
  else if(j>s&&!U.includes(j))dfs(s,j,[...U,j],[...D,g]);
 }}
 for(let i=0;i<S.length;i++)dfs(i,i,[i],[]);
 return {S,E,C};
}
function canonical(s){return Array.from({length:s.length},(_,i)=>s.slice(i)+s.slice(0,i)).sort()[0];}
for(const {m,u,v,F,h} of certs){
 const add=m===8?["2224","3233"]:["243232","5232"];
 for(const w of add)if(fit(m,[...w].map(Number))[0]!=="0")throw Error("not excluded");
 const X=graph(m,F,[...F,...add],h,u,v);
 const C=X.C[0], edges=new Set(C.I.map((i,j)=>i+":"+C.I[(j+1)%C.I.length]+":"+C.g[j]));
 if(X.C.length!==1||canonical(C.g)!==(m===8?"224233":"22325"))throw Error("critical cycle");
 const w=(i,j,g)=>+( !edges.has(i+":"+j+":"+g) );
 const d=X.S.map(()=>0);
 for(let k=0;k<X.S.length;k++)for(let i=0;i<d.length;i++)for(const [j,g] of X.E[i])d[j]=Math.max(d[j],d[i]+w(i,j,g));
 if(X.E.some((L,i)=>L.some(([j,g])=>d[j]<d[i]+w(i,j,g)))||Math.max(...d)!==(m===8?10:12))throw Error("secondary potential");
 console.log({m,states:X.S.length,cycle:C.g,range:Math.max(...d)});
}
```
