# The two saturated eight-port Hall cuts have simple cap descriptions

2026-12-11. Euler's eight-terminal census for connected Hajós packet splicing finds two orbits of maximal 3×33 incompatibility rectangles, of sizes 210 and 560 on the three-type side. Here are the exact configurations and analytic counts of their 33 forbidden partners. This refines [the six-port Hall interface](kaczynski_hajos_six_terminal_sixty_five_hall_cuts_20261211.md); it assumes valid local path-packet inventories.

* **Two-edge cap (210 triples).** Fix two disjoint port edges. Take the three matchings containing both.
* **Parity cap (560 triples).** Fix one port edge. Split the remaining six ports into two triples and take the three completions from either one parity of the perfect matchings of K_(3,3).

Each of these triples has exactly 33 common incompatible neighbors. The following replay checks that they are all triples with this count (or larger), without computing the whole Hall lattice.

## Direct counts

For the two-edge cap, the partners containing at least one fixed edge already number 15+15−3=27. Partition the ports into the four fixed endpoints F and four residual endpoints R. If a partner with neither fixed edge does not mix F and R, it uses one of the two alternative pairings of F and any of the three pairings of R; all six are incompatible with every completion. If instead it has two crossing edges, the union on F of the fixed edges and the partner's internal edge forms a path that can be contracted to an edge between the two crossing endpoints in R. Together with the partner's internal residual pair this is a matching of R. Exactly the other two residual completions make an eight-cycle. If it has four crossing edges, transport the fixed pairing of F across these edges to R; again the two differing completions give an eight-cycle. Thus only the six no-crossing partners add to the initial 27.

For the parity cap, 15 partners contain the fixed port edge. For any other partner, contract the path formed by that fixed edge and its two incident partner edges. The result is a matching of the other six ports; connectivity is now equivalent to having no common edge with the chosen completion. To be incompatible with the entire triple of one parity, the residual partner must share an edge with each of their three edge-disjoint matchings. Its three edges must therefore exhaust one edge from each, so it is bipartite and of the opposite parity. There are three such residual partners. Each has three choices of which edge is the contraction and two orientations of the expansion, making 18 more. The totals of the two kinds of triples are respectively binom(8,4)·3 and 28·10·2. The constructions specify their data uniquely, since the shared edges and the connected bipartite residual graph recover the caps.

## Small independent replay

```js
const mat=S=>S.length?S.slice(1).flatMap(v=>
 mat(S.filter(x=>x!==S[0]&&x!==v)).map(A=>[10*S[0]+v,...A])):[[]];
const V=mat([0,1,2,3,4,5,6,7]),N=V.length;
const B=V.map(x=>V.reduce((m,y,j)=>{
 const A=Array.from({length:8},()=>[]);
 for(const e of x.concat(y)){const u=Math.floor(e/10),v=e%10;A[u].push(v);A[v].push(u);}
 const S=new Set([0]),Q=[0];
 for(let i=0;i<Q.length;i++)for(const v of A[Q[i]])if(!S.has(v)){S.add(v);Q.push(v);}
 return S.size===8?m:m|(1n<<BigInt(j));
},0n));
const pc=x=>{let a=0;while(x){x&=x-1n;a++;}return a;};
let two=0,parity=0;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){
 const n=pc(B[i]&B[j]&B[k]);
 if(n>33)throw Error("larger triple");
 if(n!==33)continue;
 const A=[V[i],V[j],V[k]],shared=A[0].filter(e=>A.every(x=>x.includes(e)));
 if(shared.length===2){two++;continue;}
 if(shared.length!==1)throw Error("missing cap");
 const E=A.flat().filter(e=>e!==shared[0]);if(new Set(E).size!==9)throw Error("not disjoint");
 const u=Math.floor(E[0]/10),adj=Array.from({length:8},()=>[]);
 for(const e of E){const a=Math.floor(e/10),b=e%10;adj[a].push(b);adj[b].push(a);}
 const X=new Set([u]),Y=new Set(adj[u]);
 for(const v of Y)for(const x of adj[v])X.add(x);
 if(X.size!==3||Y.size!==3||[...X].some(x=>Y.has(x)||adj[x].length!==3||adj[x].some(y=>!Y.has(y))))
  throw Error("wrong bipartition");
 parity++;
}
if(two!==210||parity!==560)throw Error("orbit census");
```

This identifies the largest nonsingleton cuts claimed in the eight-port census; the bound on other rectangle sizes is Euler's separate full-lattice computation.
