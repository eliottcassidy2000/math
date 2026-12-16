# One wrong read on a linked tournament comparison board

**Exact finite comparison theorem, not a Collatz descent theorem.** Fix a labeled reference orientation. Each site has a binary frame x_i. At the allowed pair ij, the reversed-arc indicator is x_i XOR x_j. Queries are physical edges; no rereads, at most one lie. Decide whether x is constant, not which frame changed. Along an ordered clock a contiguous switched block creates exactly two breaks. The theorem allows *all* nonconstant x, not only single blocks. Multiplying signs gives the same model for relative ±1 transport on comparison charts.

On a complete board K_n, n≥4, the nonadaptive minimum is ceil(3n/2), and the adaptive minimum is n+2. On K_3 the task is impossible. Restricted to the 15 actual edges of Petersen, the exact budgets are 15 and 12 respectively. The cube has 12 and 10; the octahedron has 9 and 8. For the octahedral fixed upper bound, take the triangular prism consisting of the triangles (0,2,4),(1,3,5) and matching 03,25,41 in the complement-of-matching presentation.

## Proof

A fixed test bank F works iff it is spanning and 3-edge-connected: its smallest nonzero Hamming word is a minimum cut, and the radius-one balls of this word and zero must be disjoint. For complete boards the degree sum lower bound is attainable. On even n take a cycle and its antipodal matching: any two-edge cut of the cycle separates a single interval, and the antipodal matching crosses it (take the smaller shore). On odd n subdivide one edge of the even construction and give the new vertex one additional edge to a third vertex. A cut splitting the old vertices cannot lose any crossings; the singleton new-vertex cut has three.

For the adaptive upper bound on K_n, read the edges of a spanning cycle. A true cut has even cycle parity. Zero reported ones proves the null; two or more disprove it. One reported one spends the lie. Removing that edge leaves a path whose endpoint-to-endpoint XOR is the distinguished edge bit. Two unused chords suffice to detect a nonzero cut: for n≥5 partition the path into two intervals of lengths at least two and query their endpoint chords. Any possible nonzero cut in this branch has exactly one additional break somewhere on the path. For n=4 the two length-two subpaths overlap and still cover every candidate.

For the lower bound, the all-zero transcript must be a spanning bridgeless graph, else a cut can lie once and match it. Fewer than n reads are impossible. Suppose at most n+1 reads. If the last edge of the all-zero transcript touches a degree-two vertex, replying one there instead makes the null (a lie on that edge) and the singleton cut (a lie on its other queried edge) indistinguishable if this was read n+1. If the transcript has n+1 edges and both endpoints of its last edge have degree at least three, removing that edge leaves a spanning 2-regular graph. It must be connected since the added edge cannot join components without becoming a bridge. In this case, or if the all-zero branch had length n, the first n queries are a cycle. Reply one instead at query n, on e. The alternative nonzero cuts can have their other break at *any* edge of the path C−e. No unused chord straddles every possible break: that would require the same endpoints as e. One remaining read cannot suffice. This proves n+2, including for any restriction of K_n supporting a protocol.

In a graph with restricted comparison edges, once the first reported one e occurs the optimal continuation follows its zero branch; any additional one rules out the null. For a candidate set S of zero reads, it is safe to accept zero iff (i) S connects the vertices and (ii) the endpoints of e remain connected after deletion of any one edge of S. Indeed a candidate nonzero cut not crossing e must avoid S altogether; a cut crossing e may meet at most one edge of S. This gives an exact backwards subset recursion; no space of decision trees needs enumerating. For a state with no reported ones the recursion terminates at a connected bridgeless S, otherwise minimize the larger of the two continuation depths. The three-bit threshold comes from a third route, not from a new independent coordinate. Petersen reaches the optimum even without a spanning cycle; cube and octahedron show that regular three-dimensional faces are not equivalent to cubic comparison degree.

The transport ledger is the actual signed incidence matrix. Along a path the intermediate frame labels cancel in pairs; on a cycle the sum is zero. The corresponding integral energy is a Laplacian quadratic form; binary probe support is the cut code, not an integral height bound. This is a sign-only reconstruction sector, not a lifted Collatz transition or an absolute shtuka.

[Named versus pooled CRT information](https://github.com/eliottcassidy2000/abstract-structures/blob/8b24607322edcaa9008bc5a2459c9060819f4005/abstract-concepts/gilbreath-all-order-bucket-mobius-and-permanent-fourth-interaction.md) is a parallel marked/unmarked distinction. Here the two breaks suffice for detection on a cycle only once the possible single lie has been located or spent.

## Exact replay (Node.js)

```js
function solve(n,E){
let M=1<<E.length, rc=new Uint16Array(M), opt=new Uint8Array(M), take=new Int8Array(M), one=Array.from(E,()=>new Uint8Array(M));
const conn=(s)=>{let c=(1<<n)-1, v=1;while(true){let w=v;for(let i=0;i<E.length;i++)if(s>>i&1){const [a,b]=E[i];if((v>>a&1)!=(v>>b&1))w|=1<<a|1<<b;}if(w===v)return v;v=w;}};
for(let s=0;s<M;s++)rc[s]=conn(s);
let full=(1<<n)-1;
for(let i=0;i<E.length;i++){
 let bit=1<<i,[a,b]=E[i];
 for(let s=M-1;s>=0;s--)if(!(s&bit)){
 let valid=rc[s]===full;
 if(valid)for(let x=s;x;x&=x-1){let k=x&-x;if(rc[s^k]!==full){ // determine whether the bridge separates a,b, possibly on non-root side
 let c=rc[s^k];if((c>>a&1)!==(c>>b&1)){valid=false;break;}
 }}
 if(valid)continue;
 let r=200;for(let x=(M-1)^s^bit;x;x&=x-1)r=Math.min(r,1+one[i][s|(x&-x)]);
 one[i][s]=r;
 }}
for(let s=M-1;s>=0;s--){let ok=rc[s]===full;for(let x=s;ok&&x;x&=x-1)ok=rc[s^(x&-x)]===full;
if(ok)continue;let r=200;
for(let x=(M-1)^s;x;x&=x-1){let u=x&-x,i=31-Math.clz32(u),a=1+Math.max(opt[s|u],one[i][s]);if(a<r){r=a;take[s]=i;}}opt[s]=r;
}
let s=0,path=[];while(opt[s]&&opt[s]<200){let i=take[s];path.push([E[i],one[i][s]]);s|=1<<i;}
return [opt[0],path];
}
const K=n=>Array.from({length:n},(_,i)=>Array.from({length:i},(_,j)=>[j,i])).flat();
let P=[],C=[],O=[];
for(let i=0;i<5;i++)P.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
for(let i=0;i<8;i++)for(let j=0;j<3;j++)if(!(i>>j&1))C.push([i,i|1<<j]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!=(j>>1))O.push([i,j]);
const out=[solve(3,K(3))[0],solve(4,K(4))[0],solve(5,K(5))[0],solve(10,P)[0],solve(8,C)[0],solve(6,O)[0]];
if(String(out)!=="200,6,7,12,10,8")throw Error(out);
let min=15;
for(let s=1;s<1<<9;s++)min=Math.min(min,P.filter(([a,b])=>(s>>a&1)!==(s>>b&1)).length);
if(min!==3)throw Error(min);
```
