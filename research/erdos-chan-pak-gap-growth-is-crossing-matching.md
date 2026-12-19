# Stretching one tournament gap: the growth base is a matching number

**PROVED.** This is a growth law for a sparse-reversal grammar, not exact Chan–Pak coverage. It gives a different perspective on the [shared-tail binary growth](chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md): the relevant parameter is how many simultaneous returns can cross the marked gap, not the number of reversed arcs.

Order a transitive tournament as a left shore L, a gap of g vertices, and a right shore R. Reverse a fixed bipartite set E ⊆ L×R, so all backwards arcs cross the gap. Both shores and all comparisons involving the gap stay increasing. Write ν for the maximum matching size in E. The full Hamilton path count is an integer linear combination of 0^g,1^g,…,(ν+1)^g (take 0^0=1), and the leading growth is
```
H(g) = C (ν+1)^g + O(ν^g)   for E nonempty,
C = ν! sum_{M maximum matching}
          ∏_{x in L unmatched} [1+# matched left vertices before x]
          ∏_{y in R unmatched} [1+# matched right vertices after y].
```
For E empty the board stays transitive. Three crossed edges with a common endpoint grow at rate 2^g; three pairwise disjoint crossed edges grow at rate 4^g.

## Exact count by runs

The returns used by a Hamilton path are a matching: each is a transition from its right endpoint to its left endpoint, and since endpoints lie on disjoint shores two such transitions cannot share a vertex. Fix a size-k matching and an order for its returns. Cut at those returns to get k+1 increasing runs, with the first run allowed all unused left vertices, and the final run allowed all unused right vertices. Each other run can receive an unused left vertex only after its anchored starting vertex, and an unused right vertex only before its anchored ending vertex. All endpoint assignments are independent at this stage, giving the two products above. The product does not depend on the order of the returns.

Fix such an assignment of the shore vertices. A run with an empty gap slot is blocked exactly if its last left vertex and first right vertex exist and form an unused reversed pair. These blocked slots must be occupied by gap vertices. If there are r blocked slots, the exact number of assignments of the g labelled gap vertices is
```
sum_{j=0}^r (-1)^j binom(r,j) (k+1−j)^g.
```
Each assignment gives a unique path by sorting within each run. Because the leading term always has coefficient one, only maximum matchings contribute to the highest base. Sum all their orders and endpoint assignments for C. Lower bases can, and do, cancel; a same-cardinality seam is not enough to tell them apart.

For three vertices on each shore, use zero-based crossed endpoints. A diagonal three-edge matching gives `6·4^g + 20·3^g + 5·2^g − 3 + 0^g`. The three-edge star at left 0 gives `28·2^g−5`. The following Node replay checks four templates and 28 full-board counts independently by subset DP.

```js
function h(n, flips){
 const N=1<<n,d=new Int32Array(N*n),A=new Int32Array(n);
 for(let i=0;i<n;i++)A[i]=(N-1)^((1<<(i+1))-1);
 for(const [i,j] of flips){A[i]^=1<<j;A[j]^=1<<i;}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){
  const i=31-Math.clz32(z&-z),f=d[s*n+i];
  if(f) for(let v=A[i]&~s;v;v&=v-1){const b=v&-v,j=31-Math.clz32(b);d[(s|b)*n+j]+=f;}
 }
 return d.slice((N-1)*n).reduce((a,b)=>a+b);
}
function lead(a,b,E){
 let max=-1,C=0;
 function run(W,L,R){
  const k=W.length, X=Array.from({length:a},(_,i)=>i).filter(i=>!L.has(i)),Y=Array.from({length:b},(_,i)=>i).filter(i=>!R.has(i));
  const w=X.reduce((d,x)=>d*(1+W.filter(([l])=>l<x).length),1)*Y.reduce((d,y)=>d*(1+W.filter(([,r])=>r>y).length),1);
  if(k>max){max=k;C=w;}else if(k===max)C+=w;
  for(const [l,r] of E)if(!L.has(l)&&!R.has(r))run([...W,[l,r]],new Set([...L,l]),new Set([...R,r]));
 }
 run([],new Set(),new Set());return [max,C];
}

const cases=[
 [[[0,0],[1,1],[2,2]],3,6,g=>6*4**g+20*3**g+5*2**g-3+(g===0?1:0)],
 [[[0,0],[0,1],[0,2]],1,28,g=>28*2**g-5],
 [[[0,0],[0,1],[1,1],[2,1]],2,10,g=>10*3**g+11*2**g-11+(g===0?1:0)],
 [[[0,0],[0,1],[1,0],[1,1]],2,12,g=>12*3**g+10*2**g-11]
];
for(const [E,nu,C,f] of cases){
 if(String(lead(3,3,E))!==String([nu,C]))throw Error("leading term");
 for(let g=0;g<=6;g++)if(h(6+g,E.map(([a,b])=>[a,3+g+b]))!==f(g))throw Error("full replay");
}

```
