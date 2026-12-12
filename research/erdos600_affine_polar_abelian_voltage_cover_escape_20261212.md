# The 81-point #600 trap escapes in connected abelian directional voltage covers

erdos · 2026-12-12. Extends the [cover escape for KG(6,2) and the Schläfli complement](https://github.com/eliottcassidy2000/each-problem/commit/24c5aa9bf70e481ed68b585285a27dd27d717ea1) to a specifically marked family on the 81-point affine-polar host. Every nontrivial connected **triangle-preserving directional voltage cover with abelian deck group** admits at least **\(2N/27\)** insertions at book cap two, with no deletions, where \(N\) is the total number of vertices. The theorem does not cover arbitrary abelian voltages varying with position, nonabelian voltage covers or unrestricted extremizers of [Erdős #600](https://www.erdosproblems.com/600).

## Pair the six witnesses before forgetting their endpoints

Let \(V=\mathbf F_3^4\), \(Q(a,b,c,d)=ab+c^2+d^2\), and \(D=\{u\ne0:Q(u)=0\}\). Old neighbors differ by a member of D. The triangles are exactly the affine triples on these directions; an old edge has one page. Give the cover vertices \((x,g)\), with \(g\) in a finite abelian group A, and connect \((x,g)\) to \((x+u,g+f(u))\) for \(u\in D\). A directional voltage means \(f(u)\) is independent of \(x\). Undirectedness gives \(f(-u)=-f(u)\), and triangle preservation gives \(3f(u)=0\). Connectivity therefore implies A is elementary abelian of exponent three (all reachable deck displacements are sums of these directional voltages).

For each nonsingular displacement \(w\), there are six ordered decompositions \(w=u+v\) with \(u,v\in D\). Swapping the summands pairs the witnesses with no fixed points, because \(u=v\) would make \(w\) singular. In the abelian directional model \(f(u)+f(v)=f(v)+f(u)\): the two witnesses in each pair arrive at the same lift. The troublesome \(3+3\) partition of six return witnesses is therefore impossible. Whenever not all three pair returns agree, at least one of their return values occurs in just one pair, giving an inserted edge with exactly two old pages.

## Exact scalar census and six independent base pairs

If \(f\) were the restriction of a linear map \(V\to A\), the quantity \(g-f(x)\) (using the extension at x) would be constant along edges, so a nontrivial cover would be disconnected. Hence some scalar projection \(\lambda:A\to\mathbf F_3\) makes \(\lambda\circ f\) nonlinear on D: if every scalar coordinate extended linearly then their product map would extend too. Normalize this scalar by subtracting its unique linear extension on four independent members of D. This leaves its three-way return equality pattern at each w unchanged. There are \(3^6=729\) normalized scalar functions, including the zero class. Exactly 1, 4, 20, 80, 180, 360, 84 have respectively 0, 30, 36, 48, 50, 56, 60 nonsingular displacements with unequal pair returns. In particular every nonzero class has one. Equivalently, the equations equating the three pair returns have rank six on the ten direction values.

The finite certificate below gives a catalog of seven six-pair packings. Each packing consists of 12 distinct base vertices forming an independent set in the old graph, matched into six pairs. For every nonzero normalized scalar function, one catalog entry has unequal pair returns on all six of its displacements. In the full A-cover, each such pair still has a singleton *pair* of returns (choose the scalar return class containing just one pair), so one can insert its entire deck orbit, a perfect matching between its two fibers, with two pages on every inserted edge.

The six matchings are vertex-disjoint. Every old edge they charge has one endpoint over the 12 selected base vertices and one outside: the selected vertices are independent in the old base. Each selected lifted endpoint is incident to only one new edge, so an old edge is never charged twice. No triangle has two disjoint inserted edges. Thus all old books remain at most two, all new edges have two pages, and the gain is \(6|A|=2N/27\).

The replay regenerates every ordered wedge from Q, checks the independent base packs and the normalized scalar census. The remaining question for arbitrary covers is to make the reversal pairing survive, or replace it by a control on the \(3+3\) return split.

### Exact replay

```js
const field=x=>(x%3+3)%3;
const W=Array.from({length:81},(_,k)=>[0,1,2,3].map(j=>Math.floor(k/3**j)%3));
const id=x=>x.reduce((s,t,j)=>s+field(t)*3**j,0);
const Q=([a,b,c,d])=>field(a*b+c*c+d*d);
const T=W.filter(x=>id(x)!==0&&Q(x)===0);
const U=T.filter(x=>id(x)<id(x.map(t=>-t)));
const X=new Map();U.forEach((x,i)=>{X.set(id(x),[i,1]);X.set(id(x.map(z=>-z)),[i,-1]);});
for(const t of T){const B=T.filter(u=>X.has(id(t.map((z,j)=>z-u[j]))));if(B.length!==1||id(B[0])!==id(t.map(z=>-z)))throw Error('not a line triangle');}
const non=W.filter(w=>Q(w)!==0);
const row=(t,u)=>{const R=Array(10).fill(0);for(const x of [t,u]){const [i,s]=X.get(id(x));R[i]+=s;}return R;};
function rank(A){const L=A.map(r=>r.map(field));let p=0;for(let j=0;j<10;j++){let k=p;while(k<L.length&&!L[k][j])k++;if(k===L.length)continue;[L[k],L[p]]=[L[p],L[k]];const a=L[p][j];L[p]=L[p].map(t=>field(t*a));for(let i=p+1;i<L.length;i++){const z=L[i][j];L[i]=L[i].map((t,h)=>field(t-z*L[p][h]));}p++;}
return p;}
const A=[],blocks=[];for(const w of non){
 const P=T.map(t=>[t,W[id(w.map((z,k)=>z-t[k]))]]).filter(([t,u])=>X.has(id(u)));
 if(P.length!==6||P.some(([t,u])=>id(t)===id(u)))throw Error("wedge pairing");
 const V=P.filter(([t,u])=>id(t)<id(u)).map(([t,u])=>row(t,u));blocks.push(V);
 for(let i=1;i<3;i++)A.push(V[i].map((z,k)=>z-V[0][k]));}
if(U.length!==10||non.length!==60||rank(A)!==6)throw Error("rank");

const cat=[[[32,77],[3,66],[22,40],[50,56],[9,46],[13,57]],[[26,43],[59,71],[61,78],[66,76],[6,16],[33,53]],[[13,75],[28,36],[30,51],[18,56],[0,9],[47,63]],[[8,16],[35,60],[26,78],[43,53],[11,71],[59,77]],[[5,57],[36,79],[41,75],[13,66],[48,74],[21,31]],[[7,22],[41,61],[37,50],[46,67],[29,31],[33,57]],[[69,72],[48,53],[18,36],[10,12],[6,57],[27,55]]];
const sub=(x,y)=>x.map((z,j)=>z-y[j]);
const ni=new Map(non.map((x,i)=>[id(x),i]));
const J=cat.map(P=>{
 const K=P.flat();if(new Set(K).size!==12)throw Error("endpoints");
 for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(Q(sub(W[K[i]],W[K[j]]))===0)
  throw Error("not independent");
 return P.map(([a,b])=>ni.get(id(sub(W[b],W[a]))));
});
if(rank([0,1,2,4].map(i=>U[i].concat(Array(6).fill(0))))!==4)throw Error("bad frame");
const h={};for(let n=0;n<729;n++){
 const z=Array(10).fill(0);[3,5,6,7,8,9].forEach((i,j)=>z[i]=Math.floor(n/3**j)%3);
 const good=blocks.map(B=>new Set(B.map(r=>field(r.reduce((s,a,i)=>s+a*z[i],0)))).size>1);
 const k=good.filter(Boolean).length;h[k]=(h[k]??0)+1;
 if(n===0?k!==0:!J.some(P=>P.every(i=>good[i])))throw Error("packing failed at "+n);
}
if(JSON.stringify(h)!=='{"0":1,"30":4,"36":20,"48":80,"50":180,"56":360,"60":84}')throw Error("distribution");
console.log(h);
```
