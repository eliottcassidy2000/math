# Shared edge errors in the Paley(7) torus: exact two-error correction

This is the input-error model, not independent false triangle reports. Start with a cochain x on the 21 oriented edges whose genuine sums on the 14 surface faces vanish. Its two integral periods need not vanish. The received edge values are y=x+e, with e supported on a few edges. Values may lie in any nontrivial abelian group. Compute face sums on the *received* cochain; a wrong edge changes both incident faces in a correlated way. The two periods are named in the [Paley frieze dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md).

**Result.** Two arbitrary shared-edge errors can always be corrected, including both winding periods. Three cannot always be corrected, even if the only goal is the winding pair. With one wrong edge, the two nonzero face residuals identify the unique dual edge and the signed residual fixes its correction.

The consistent face orientation turns the signed face-sum matrix into the incidence matrix of the dual graph: every edge column has one +1 and one −1. Its graph is simple with girth six. Indeed the replay gives two parts of seven faces and no cycle of length below six. Any nonzero circulation must contain a cycle in its support, by repeatedly peeling leaves. Thus distinct error patterns of support at most two have different face syndromes, since their difference is supported on at most four edges. To decode, try the empty support, the 21 singleton supports and the 210 pairs, solving their forest flows by leaf peeling. Subtract the unique consistent pattern and read the two periods from corrected edges.

**Why three is sharp for periods.** The dual has 28 six-cycles. Seven carry no period; seven each carry absolute period pairs (1,0), (0,1), (1,1) in the specified integral basis. A signed unit circulation c on any winding six-cycle is a closed cochain with nonzero period, after multiplying by an arbitrary nonzero element of the coefficient group. Split its support into two triples. The received edge vector equal to c on the first triple and zero elsewhere is within three edge changes of both zero and c. Thus it cannot identify the true periods, even if every edge is read exactly after corruption.

**How many face syndromes need to be computed?** If only these face-sum probes may be used to decode the *error vector*, the exact budgets are 12 probes for one bad edge and 13 for two. Deleting unprobed face rows yields a forest-supported invisible error precisely when the forest has a path between two unprobed vertices: internal conservation peels all other branches. The minimum invisible support is therefore the smaller of the girth and the minimum graph distance between any two unprobed faces (use infinity for fewer than two). For one error this distance must exceed two; the dual is bipartite of diameter three, and two same-part vertices have distance two. Omit two faces at distance three, and no third can be omitted. For two errors the distance must exceed four, so at most one can be omitted. This counts computed face syndromes from shared data, not an adversary that can falsify those probe values independently.

## Exact finite replay

```js

const V=7, A=(i,j)=>[1,2,4].includes((j-i+V)%V), E=[],F=[];
for(let i=0;i<V;i++)for(let j=0;j<V;j++)if(A(i,j))E.push([i,j]);
const ei=(i,j)=>E.findIndex(([a,b])=>a===i&&b===j);
for(let a=0;a<V;a++)for(let b=a+1;b<V;b++)for(let c=b+1;c<V;c++){
 let t=[a,b,c];if(A(a,c)) t=[a,c,b];
 if(t.every((u,i)=>A(u,t[(i+1)%3])))F.push(t.map((u,i)=>ei(u,t[(i+1)%3])));
}
const D=E.map((_,i)=>F.flatMap((l,j)=>l.includes(i)?[j]:[]));
const col=Array(F.length);col[0]=0;
for(let r=0;r<F.length;r++)for(const [u,v] of D)if(col[u]!==undefined||col[v]!==undefined){
 if(col[u]===undefined)col[u]=1-col[v];if(col[v]===undefined)col[v]=1-col[u];
 if(col[u]===col[v])throw Error("bipartition");
}
const C=Array.from({length:F.length},()=>[]);
D.forEach(([u,v],i)=>{C[u].push([v,i,col[u]===0?1:-1]);C[v].push([u,i,col[v]===0?1:-1]);});
function period(x,P){return P.reduce((z,i,k)=>{let j=P[(k+1)%3];return z+(A(i,j)?x[ei(i,j)]:-x[ei(j,i)]);},0);}
const cy=[];
for(let a=0;a<F.length;a++){
 function walk(u,seen,edges){
  for(const [v,i,s] of C[u]){
   if(v===a&&edges.length>=2&&edges[0][0]<i){
    let w=Array(E.length).fill(0);for(const [j,t] of edges.concat([[i,s]]))w[j]=t;
    const p=[[0,6,5],[0,6,3]].map(P=>period(w,P));
    cy.push([edges.length+1,p,w]);
   }
   if(v>a&&!seen.includes(v)&&edges.length<5)walk(v,seen.concat(v),edges.concat([[i,s]]));
  }
 }
 walk(a,[a],[]);
}
const by={};for(const [k,p] of cy){const key=k+":"+p.map(x=>Math.abs(x)).join();by[key]=(by[key]??0)+1;}

const dd=C.map((_,i)=>{
 let d=Array(C.length).fill(-1),q=[i];d[i]=0;for(const x of q)for(const [y] of C[x])if(d[y]<0){d[y]=d[x]+1;q.push(y);}return d;
});
if(F.length!==14||D.some(e=>e.length!==2)||new Set(D.map(e=>e.join())).size!==21||
 Math.max(...dd.flat())!==3||dd.some((R,i)=>R.some((d,j)=>i!==j&&col[i]===col[j]&&d!==2))||
 JSON.stringify(by)!=='{"6:1,1":7,"6:0,0":7,"6:0,1":7,"6:1,0":7}')throw Error("Paley dual census");

```
