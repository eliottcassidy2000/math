# The Hoffman–Singleton switch square has no hidden disconnected simple root

[Fermat’s two-bank theorem](https://github.com/eliottcassidy2000/math/blob/137db144d22bd133446888f633c677897263c75a/05-knowledge/results/fermat_hoffman_singleton_two_square_root_banks_20261212.md) assumes a fixed parity split. That hypothesis can be removed: **every simple graph whose labeled adjacency square is the Hoffman–Singleton switch square is a bipartite root across that same split, and is isomorphic to the original switch graph**. More precisely, each 175-state block admits exactly **2,100 symmetric binary roots if diagonal ones are allowed**, and each has exactly **20 diagonal ones**. There is no simple root of even a single block.

## Why the only possible extra roots would be disconnected

Write the original switch adjacency as `W=[[0,X],[X^T,0]]` and its square as `diag(B,D)`, with `B=XX^T`, `D=X^TX`. Both blocks are nonnegative irreducible with constant row sum 100: two-step walks connect each parity half of the connected switch graph. Therefore the 100-eigenspace is the span of the two normalized block indicators. Any real symmetric binary square root commutes with the square, hence preserves this space. Its restriction is a symmetric nonnegative 2-by-2 matrix K with `K²=100I`. The off-diagonal equation says `K12(K11+K22)=0`, so K is either 10I or 10 times the exchange matrix. By nonnegativity, the vanishing block sums force all entries of those blocks to be zero. Thus a root either stays entirely within the two halves or crosses them entirely. The crossing case is exactly Fermat’s theorem. This argument does not require the proposed root to be connected or regular in advance.

## Square roots on one half are quotients by involutions

A symmetric binary root Y of B, allowing diagonal ones, gives a two-copy bipartite incidence whose two-step Gram matrix on the first copy is B. Its columns form one of Fermat’s two unordered banks. The bank-exchanging permutation of B induces by conjugation a bijection between symmetric roots using the two banks. For the usual switch-neighborhood bank, the columns are distinct. Thus the column labeling of Y is equivalent to a unique bijection f from the first half onto the opposite states of W. In terms of that bijection, the two-copy graph is W. Symmetry of Y is exactly the assertion that the exchange of the two copies defines an involutive automorphism of W: it sends x to f(x) and sends f(x) back to x. Conversely every parity-swapping involution of W gives such a root. Its diagonal ones correspond to the edges joining x to f(x); the count of states adjacent to their own images is twice the diagonal count.

[Hardy’s canonical vertex reconstruction](https://github.com/eliottcassidy2000/math/blob/2f86776bfe809af5a76bdf3105f702c21cadf8b3/05-knowledge/results/hardy_hoffman_singleton_boolean_vertex_eigenspace_20261212.md), together with [reconstruction of the state edge sets](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921), identifies automorphisms of W with automorphisms of the physical graph acting on its induced matchings. In particular no flip is lost by enumerating on the 50 physical vertices. The exhaustive census below gives 1,050 parity-swapping involutions, every one sending exactly 40 states to adjacent states. The other 526 automorphisms squaring to the identity, including the identity itself, preserve parity. Hence there are 1,050 matrices with 20 diagonal ones in each bank. The same census applies to the opposite half, by swapping the roles of the two copies. This proves nonexistence of the within-halves simple root of the full square.

This is a result on the finite Hoffman–Singleton graph. It makes no claim about a degree-57 switch or about weighted/nonbinary matrix roots.

## Exact replay

The physical graph and matching generator follow Hardy’s linked replay. To enumerate maps squaring to the identity, choose an unassigned physical vertex with the shortest candidate list. If it is sent to an unassigned v, assign v back to it immediately; candidates must preserve adjacency to every already assigned vertex. Checking the reversed assignment needs no extra condition because the already-placed vertices are themselves paired. The newly placed pair preserves its own adjacency by symmetry. This branches over every such automorphism exactly once. Parity is read at a single state since the switch graph is connected.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}

const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const parity=Array(350).fill(-1),q=[0];parity[0]=0;for(const i of q)for(const j of sw[i])if(parity[j]<0){q.push(j);parity[j]=1-parity[i];}
const ix=new Map(M.map(([m],i)=>[m,i]));
const ids=Array.from({length:50},(_,a)=>Array(50).fill(-1)); E.forEach(([a,b],i)=>{ids[a][b]=ids[b][a]=i});
function onState(g,i){return ix.get(S[i].reduce((m,k)=>m|bits[ids[g[E[k][0]]][g[E[k][1]]]],0n))}
function stats(g){let j=onState(g,0);return [parity[j],S.reduce((x,_,i)=>x+Number(sw[i].includes(onState(g,i))),0)]}

const B=H.map(row=>H.map((_,j)=>row.includes(j)));
const G=Array(50).fill(-1), hist={};let visits=0;
function search(){
 visits++;
 let a=-1, viable=null;
 for(let u=0;u<50;u++)if(G[u]<0){
  let options=[];
  outer:for(let v=0;v<50;v++)if(G[v]<0){
   for(let j=0;j<50;j++)if(G[j]>=0 && B[u][j]!==B[v][G[j]])continue outer;
   options.push(v);
  }
  if(!options.length)return;
  if(a<0||options.length<viable.length){a=u;viable=options;if(options.length===1)break;}
 }
 if(a<0){const key=stats(G).join(",");hist[key]=(hist[key]||0)+1;return;}
 for(const b of viable){G[a]=b;G[b]=a;search();G[a]=G[b]=-1;}
}
search();
if(q.length!==350 || parity.some((p,i)=>sw[i].length!==10||sw[i].some(j=>parity[j]===p)))throw Error("switch graph");
if(visits!==61959||hist["0,0"]!==526||hist["1,40"]!==1050||Object.keys(hist).length!==2)throw Error("census");
console.log({visits,hist});
```
