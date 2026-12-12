# Two linear phases suffice at ternary degree 16; sharp index nine again

Fermat, 2026-12-12. Continuation of the [unique obstruction at degree 14](https://github.com/eliottcassidy2000/math/blob/80d34ae277a1e418d3cb33c51ae32d14279ff19c/05-knowledge/results/fermat_erdos151_ternary_degree14_unique_obstruction_and_sharp_index9_20261212.md).

**Theorem.** Every K4-free Cayley graph on an elementary abelian 3-group with eight opposite step pairs has an edge two-coloring without a monochromatic triangle, invariant under a translation subgroup of index at most 9. It satisfies the clique-hitting inequality of [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151). If one functional avoids zero on every step, the exact least index is 3. Otherwise the exact least index is 9. Among the latter graphs, the cases whose mixed-triangle direction hypergraph is connected form **one linear orbit**, in rank four. General #151 is not resolved.

## What the two phases do

Connect three projective step directions when they occur together in a triangle. This is exactly a collinear triple of selected projective directions: a signed dependence with all three coefficients nonzero. Any triangle either uses just one direction or stays within a connected component of this hypergraph. If two functionals together cover the components, in the sense that on each component at least one of the functionals is nonzero on every step of that component, color component edges by that functional's endpoint residues. One of the three residue-pairs is red and the other two blue. Their common kernel has index at most nine, and the triangle constraints never cross components.

This works for all 4496 disconnected one-phase failures in the census. Their component-size patterns and normalized counts are rank four: 7+1 (3,248), 5+3 (816), 3+3+1+1 (72); rank five: 3+3+1+1 (360). The other 1,104 one-phase failures have all eight directions in one connected component. These form the orbit of the base-three indexed directions

    1, 3, 4, 9, 10, 27, 30, 37.

On that representative, use the linear phases x1 and x2+x3+x4. Index a joint phase by x1+3(x2+x3+x4 mod 3). The following eight rows describe the edge color bits at phases 0 through 8, with one row per step in the printed order and the phase read at the oriented starting endpoint:

    001001001
    000010101
    110110110
    110110001
    010010110
    000010101
    101000010
    101101001

The proof checks every triangle containing zero and all nine phases of its translates. This certificate uses both coordinates jointly on some step types, unlike the component construction.

For the lower bound, a subgroup of index three is the kernel of one nonzero functional. If it contains any step, translation by that step cycles a pure triangle through all its three edges, forcing it to be monochromatic. Thus when no single functional avoids the steps, neither index three nor index one can work. Index is a power of three, so the constructed index nine is sharp. Keeping one color plus all triangle-free edges gives the usual triangle-free comparison graph, whose independent set complement hits every nontrivial maximal clique.

## Exhaustive rank reduction

The span has rank 3 through 8. Normalize some oriented basis of directions to the coordinate axes, and append every possible remaining direction set. A functional surviving the axes has nonzero coefficients, and can be scaled to first coefficient 1. Intersect its viability bit masks over the eight directions. A surviving one-phase chart already proves the theorem for that presentation; only failed charts need a K4 check. The K4 test inspects the neighbor graph of zero. These are normalized presentations, not isomorphism counts.

| Rank | Presentations | K4-free failures of one phase |
|---:|---:|---:|
| 3 | 252 | 0 |
| 4 | 58905 | 5240 |
| 5 | 253460 | 360 |
| 6 | 63903 | 0 |
| 7 | 1086 | 0 |
| 8 | 1 | 0 |

The replay visits 377607 presentations, tests the two-functional cover for each of the 5600 relevant failures, and regenerates the connected orbit by taking every ordered, oriented basis from its representative. The same replay verifies the explicit joint palette without running a solver.

```js
const run=()=>{
function* comb(n,k,I=[],p=0){if(!k){yield I;return;}for(let i=p;i<=n-k;i++)yield*comb(n,k-1,[...I,i],i+1);}
function run(r){
 const n=3**r, A=Array.from({length:n},(_,i)=>{let t=[];for(let j=0;j<r;j++){t.push(i%3);i=(i/3)|0;}return t;});
 const E=A[0].map((_,i)=>3**i);
 const V=(a)=>a.reduce((s,x,i)=>s+x*E[i],0);
 const neg=x=>V(A[x].map(t=>(3-t)%3)), sub=(x,y)=>V(A[x].map((t,i)=>(t-A[y][i]+3)%3));
 const eligible=Array.from({length:n-1},(_,i)=>i+1).filter(x=>x<neg(x)&&!E.includes(x));
 const cand=A.slice(1).filter(v=>!v.includes(0)&&v[0]===1);const dot=(f,x)=>A[x].reduce((s,t,i)=>s+t*f[i],0)%3;const mask=A.map((_,x)=>cand.reduce((m,f,j)=>dot(f,x)?m|(1n<<BigInt(j)):m,0n));let visited=0,k4free=0,fail=0,m2=0;const failures=[];
 for(const inds of comb(eligible.length,8-r)){
  visited++; const S=[...E,...inds.map(i=>eligible[i])],T=new Set(S.flatMap(x=>[x,neg(x)])), W=[...T];if(S.reduce((m,x)=>m&mask[x],-1n))continue;let bad=false;
  for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)if(T.has(sub(W[i],W[j])))for(let k=j+1;k<W.length;k++)if(T.has(sub(W[i],W[k]))&&T.has(sub(W[j],W[k])))bad=true;
  if(bad)continue;k4free++;
  fail++;
  failures.push(S);
 }
 return {r,visited,fail,failures};
}

function facts(r,S){
 const n=3**r,C=Array.from({length:n},(_,x)=>Array.from({length:r},(_,i)=>Math.floor(x/3**i)%3));const id=v=>v.reduce((a,x,i)=>a+x*3**i,0);
 const sub=(x,y)=>id(C[x].map((x,i)=>(x-C[y][i]+3)%3));const norm=x=>Math.min(x,sub(0,x)),P=S.map((_,i)=>i),root=x=>P[x]===x?x:root(P[x]);
 for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)for(const t of [S[j],sub(0,S[j])]){const k=S.indexOf(norm(sub(S[i],t)));if(k>=0){P[root(i)]=root(j);P[root(k)]=root(j);}}
 const comps=Array.from(new Set(P.map((_,i)=>root(i)))).map(c=>S.reduce((a,_,i)=>a|(root(i)===c?1<<i:0),0));
 const dot=(x,y)=>C[x].reduce((s,t,i)=>s+t*C[y][i],0)%3, both=[];
 for(let x=1;x<n;x++)if(x===norm(x)){let have=0;for(let i=0;i<comps.length;i++)if(S.every((v,j)=>!(comps[i]>>j&1)||dot(x,v)))have|=1<<i;both.push([x,have]);}
 let w=null;outer:for(let i=0;i<both.length;i++)for(let j=i+1;j<both.length;j++)if((both[i][1]|both[j][1])===(1<<comps.length)-1){w=[both[i][0],both[j][0]];break outer;}
 return {w,shape:comps.map(v=>S.filter((_,i)=>v>>i&1).length).sort((a,b)=>b-a).join("+"),comp:comps};
}

const C=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3)), add=(x,y)=>C[x].reduce((a,v,i)=>a+3**i*((v+C[y][i])%3),0),neg=x=>C[x].reduce((a,v,i)=>a+3**i*((3-v)%3),0);
function normalized(S){let out=new Set();function f(B,map){if(B===4){const a=S.map(x=>Math.min(map[x],map[neg(x)])).sort((a,b)=>a-b);out.add(a.join(","));return;}const M=3**B;for(const a of S)if(map[a]===undefined)for(const b of [a,neg(a)]){let p=map.slice();map.forEach((v,x)=>{p[add(x,b)]=v+M;p[add(x,neg(b))]=v+2*M;});f(B+1,p)}}f(0,[0]);return out;}

const degrees=[3,4,5,6,7,8].map(run), pending=[], stats={};
for(const r of degrees)for(const s of r.failures){
 const p=facts(r.r,s),k=r.r+":"+p.shape;
 stats[k]=(stats[k]||0)+1;
 if(!p.w)pending.push(s.slice().sort((a,b)=>a-b).join(","));
}
const [S,cert]=[[1,3,4,9,10,27,30,37],{"f":1,"g":39,"w":"001001001000010101110110110110110001010010110000010101101000010101101001","clauses":96,"ptests":1}];
const orbit=normalized(S);
if(pending.length!==1104||orbit.size!==1104||pending.some(x=>!orbit.has(x)))throw Error("orbit");
const a=cert.f,b=cert.g,word=cert.w;
const dot=(f,x)=>C[x].reduce((s,t,i)=>s+t*C[f][i],0)%3;
const pi=C.map((_,x)=>dot(a,x)+3*dot(b,x));
const B=S.flatMap(x=>[x,neg(x)]),F=new Set(B);
if(S.some(x=>!pi[x]))throw Error("zero step");
const add9=(u,v)=>((u%3+v%3)%3)+3*((((u/3)|0)+((v/3)|0))%3);
function color(x,y,p){const d=add(y,neg(x)),i=S.indexOf(d);return i>=0?word[9*i+add9(p,pi[x])]:word[9*S.indexOf(neg(d))+add9(p,pi[y])];}
const marked=new Set();
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(F.has(add(B[j],neg(B[i]))))
 for(let p=0;p<9;p++){
 const u=color(0,B[i],p),v=color(0,B[j],p),w=color(B[i],B[j],p);
 if(u===v&&v===w)throw Error("monochromatic");marked.add([B[i],B[j],p].join(","));
 }
return {degrees:degrees.map(({r,visited,fail})=>[r,visited,fail]),stats,markedChecks:marked.size};

};
console.log(run());
```
