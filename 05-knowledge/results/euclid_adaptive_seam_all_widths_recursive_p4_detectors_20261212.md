# A deterministic growing family of seam detectors

[Hadamard's adaptive lower bound](https://github.com/eliottcassidy2000/math/commit/438eafd06eed7158d37a3646bc61d7f91caa2284) needs one fixed reference flip graph for which every rank-two change flips an induced-four-path bit. Here are deterministic references for **every width $m\ge6$**, with rank-two replaced by **rank at most four**. In the same binary neutral-observer model, the worst-case adaptive rank is therefore exactly $m-1$ at every $m\ge6$. Higher-arity queries and private-coordinate queries remain outside the model.

## Strong seed graphs and substitution

The read associates to every labeled four-set the bit saying its induced graph is a path $P_4$. Call a graph strong when the entire fiber of this read consists of just itself and its global complement. Complement invariance is unavoidable since $P_4$ is self-complementary.

Here are strong seeds at each width 6 through 10, given as adjacency-row bit masks with labels starting at zero:

| width | row masks |
|---:|---|
| 6 | 42,21,10,5,2,1 |
| 7 | 36,104,73,54,8,75,38 |
| 8 | 100,60,99,242,42,95,45,8 |
| 9 | 356,28,475,310,142,457,37,308,173 |
| 10 | 868,780,499,290,228,477,565,308,687,323 |

The verifier searches all graphs with the same labeled bits, fixing one edge to its seed value to remove global complement. It branches on a four-card with the fewest compatible local assignments. The exact node counts are 74,132,85,150,107; in each case precisely one labeled graph remains after the fix. A separate scan of all $2^{15}$ six-vertex graphs finds 4,080 that detect all rank-two changes (12 relabeling classes), of which 720 are strong. At width five even the best graph misses five rank-two changes, so this particular universal-reference route starts sharply at width six.

Substitute nonempty labeled graphs for the vertices of a strong seed, with every edge between child blocks prescribed by the seed. The fiber of the substituted graph consists of:
- one shared choice to complement or not complement all between-block edges;
- independent choices from each child's own fiber.

For necessity, each transversal is a seed, so any rival gives either seed or complement on it. Changing one representative keeps an entire edge in common, so the complement choice is constant over the connected graph of transversals. This fixes all between-block edges up to that one choice. For sufficiency, an induced $P_4$ either lies in one block or uses four different blocks: $P_4$ has no proper module of size two or three. Thus these local flips really are invisible.

Start with a seed of size $6,\ldots,10$ and repeatedly substitute a six-seed at one vertex, choosing the old vertex as one of the new six. This creates nested induced stages growing by five; the five choices of initial size cover every order $m\ge6$. In any nontrivial invisible change, take a transversal at a node with a flipped complement bit. The restriction of the change is the complete off-diagonal matrix of the seed size $k$, of rank $k$ for even $k$ and $k-1$ for odd $k$. In both cases it has rank at least six. This proves the stronger detection statement. The ordinary rank-two adversary from the adaptive lower bound now works deterministically at every width in range, on a fixed board chosen before any observer.

## The invisible rank ladder

For a chain starting at six, the fiber at $6+5j$ has exactly $2^{j+1}$ members. Its difference ranks have a two-state recursion. Mark a difference matrix $D$ by $q=1$ if its all-ones vector $c$ is in its image; let $F_q(t)$ count by rank. Initially $(F_0,F_1)=(1,t^6)$. On adding five labels,
$$
F'_0=F_0+(1+t^4)F_1,\qquad F'_1=t^6F_0.
$$
With no root flip the rank stays fixed and the new all-ones vector is not in the image. With a flip the five new coordinates carry the complete off-diagonal block, of rank four with radical the ones vector. Split its nondegenerate four-space off; the remaining block is $\begin{pmatrix}D&c\\c^\top&0\end{pmatrix}$. This raises rank by two just when $c$ is not in the image. The mark toggles under the flip: the image equation for the new all-ones vector requires $c^\top x=1$ and $Dx$ proportional to $c$. If $c$ is already in the image, symmetry and alternation make both possibilities $Dx=0,c$ incompatible with $c^\top x=1$; if it is not, some kernel vector has dot product one with $c$. Thus the rank increments are six and four in states 0 and 1, respectively.

This is an induced growing family of binary disagreement masks (hence realizable on labeled tournament reference boards), not a claim about deterministic Rule 30 evolution. The observable being classified is the labeled induced-$P_4$ signature, not the unlabeled graph spectrum.

## Replay

```js
const seeds=[[6,[42,21,10,5,2,1]],[7,[36,104,73,54,8,75,38]],[8,[100,60,99,242,42,95,45,8]],[9,[356,28,475,310,142,457,37,308,173]],[10,[868,780,499,290,228,477,565,308,687,323]]];
const verify=(n,seedCount=15)=>{
const E=[],idx=Array.from({length:n},()=>Array(n));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=E.length;E.push([i,j]);}
const cards=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)cards.push([[a,b],[a,c],[a,d],[b,c],[b,d],[c,d]].map(([u,v])=>idx[u][v]));
const touches=Array.from({length:E.length},()=>[]);cards.forEach((A,j)=>A.forEach((v,k)=>touches[v].push([j,1<<k])));
const P=Array.from({length:64},(_,m)=>{let g=[0,0,0,0],z=0;[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]].forEach(([a,b],i)=>{if(m>>i&1){z++;g[a]++;g[b]++;}});return +(z===3&&g.every(x=>x===1||x===2));});
const table=Array.from({length:2},(_,a)=>Array.from({length:64},(_,h)=>Array.from({length:64},(_,v)=>{const x=[];for(let j=0;j<64;j++)if(P[j]===a&&(j&h)===v)x.push(j);return x;})));
const Cfound=[];
for(let z=0;z<1;z++){
 const C=E.map(([i,j])=>seedCount[i]>>j&1);

 const S=cards.map(e=>P[e.reduce((s,v,j)=>s|(C[v]<<j),0)]),H=new Uint8Array(cards.length),V=new Uint8Array(cards.length),W=new Int8Array(E.length).fill(-1);
 let nodes=0,count=0,limit=false;const sol=[];
 function set(v,b){W[v]=b;for(const [j,k] of touches[v]){H[j]|=k;if(b)V[j]|=k;}}
 function clear(v){W[v]=-1;for(const [j,k] of touches[v]){H[j]&=~k;V[j]&=~k;}}
 function dfs(){
  if(++nodes>900000){limit=true;return;}
  let best=-1,score=Infinity;for(let j=0;j<cards.length;j++){
   const F=table[S[j]][H[j]][V[j]];if(!F.length)return;if(H[j]===63)continue;
   if(F.length<score){score=F.length;best=j;}
  }
  if(best<0){count++;if(sol.length<3)sol.push(W.join(""));return;}
  const b=[...table[S[best]][H[best]][V[best]]],Q=cards[best].flatMap((v,k)=>W[v]<0?[[v,k]]:[]);
  for(const f of b){for(const [v,k] of Q)set(v,f>>k&1);dfs();for(const [v] of Q)clear(v);if(limit||count>=2)return;}
 }
 set(0,C[0]);dfs();if(count===1&&!limit){
  const R=Array(n).fill(0);E.forEach(([i,j],k)=>{if(C[k]){R[i]|=1<<j;R[j]|=1<<i;}});
  return {n,z,nodes,R,ones:S.reduce((a,b)=>a+b,0)};
 }
 Cfound.push([z,nodes,count,limit]);
}
return {n,Cfound};};
console.log(seeds.map(([n,R])=>verify(n,R)));
console.log((()=>{
function rk(R){const P=[];let q=0;for(let v of R)while(v){const i=v.toString(2).length-1;if(!P[i]){P[i]=v;q++;break;}v^=P[i];}return q;}
const all=n=>(1n<<BigInt(n))-1n;
const out=[];
for(let L=0;L<=7;L++){
 const F=[{},{}];for(let b=0;b<1<<(L+1);b++){
  let n=6,m=b&1,q=b&1,R=Array.from({length:n},(_,i)=>m?all(n)^(1n<<BigInt(i)):0n),rank=m*6;
  for(let j=1;j<=L;j++){
   const e=b>>j&1,nn=n+5,A=all(nn)^all(n);
   R=R.map(v=>e?v|A:v).concat(Array.from({length:5},(_,i)=>e?all(nn)^(1n<<BigInt(n+i)):0n));
   if(e){rank+=q?4:6;q^=1;}else q=0;n=nn;
  }
  if(rk(R)!==rank||Number(rk(R.concat(all(n)))===rank)!==q)throw Error("rank recurrence");
  F[q][rank]=(F[q][rank]??0)+1;
 }out.push([6+5*L,F]);
}return out;
})());
```
