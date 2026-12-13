# A full-tournament obstruction for the directed-book approach to Erdős #600

In [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), undirected graphs are required to have every edge in a triangle. The open questions compare successive book-size thresholds. A book-one graph (every edge in exactly one triangle) can always orient all its triangles cyclically as a **partial** tournament, because the triangles are edge-disjoint. The following theorem says that completing all missing pairs to a full tournament while imposing a fixed directed book cap cannot be a faithful model of those examples.

## Linear-size bound

For an arc e of a full tournament put b(e)=the number of **directed** triangles containing it. Call the set of arcs with b(e)>0 the cyclic support. If max b(e)≤r, r≥1, then
```text
|cyclic support| ≤ (4r−3)n.
```
The bound allows arbitrarily many other arcs with no cyclic page.

**Proof.** At a vertex v let X be its out-neighbors u such that v→u belongs to a directed triangle. For any u∈X choose a witness w with v→u→w→v. For each x∈X with x→u, exactly one of x→w or w→x holds. In the first case w→v→x→w is a page on w→v, distinct from the page with u. In the second case u→w→x→u is a page on u→w, distinct from the page with v. Each group therefore has size at most r−1. The subtournament induced by X has maximum indegree at most 2r−2, whence |X|≤4r−3 by its average indegree (and X may be empty). Sum over v.

The dependence on rn is necessary up to the constant: take three transitive r-vertex blocks and orient their joins as a 3-cycle. Every interblock arc has exactly r pages and every within-block arc has none. This gives rn support arcs on n=3r vertices, and placing copies in an ordinal sum preserves that ratio. At r=1 the exact maximum is 3 floor(n/3). In fact every vertex has at most one cyclic outgoing and at most one cyclic incoming arc (reverse the proof), so the directed triangles in the support are vertex-disjoint. Each vertex outside a directed triangle sees its three vertices in a uniform direction, or it itself belongs to a triangle with two of them. Hence each triangle is a homogeneous block; contracting the blocks gives a transitive tournament, as a directed triangle of blocks would itself force extra cyclic support. The full cap-one class is exactly ordinal sums of singletons and directed triangles.

## A quantitative barrier for faithfully completing dense book-one graphs

Let M=3^d and let D consist of integers with d ternary digits all 0 or 1 (allowing 0). Then |D|=2^d and D is 3-term-progression-free, because x+y=2z has no carries on either side and each digit equality forces the three digits identical.

Take three disjoint banks of sizes M, 2M, 3M. For every 0≤x<M and a∈D include the triangle with coordinates (x,x+a,x+2a) and its edges. Each edge determines its generating (x,a) uniquely; a triangle made from edges generated with potentially different steps would require a+b=2c with a,b,c∈D, hence a=b=c and is one of the prescribed triangles. Thus its maximum undirected book is exactly one and it has 3M·2^d edges on n=6M vertices.

In a tournament completion retaining some cyclic orientation of **every** prescribed triangle, all these edges lie in the cyclic support. Therefore the completed tournament's directed book cap must satisfy
```text
r ≥ 3/4 + 2^d/8.
```
This is unconditional and grows like n^(log_3 2) on these sizes. The obstruction is different from [the XOR obstruction for partially oriented repairs](https://github.com/eliottcassidy2000/each-problem/commit/cd7c25170d24061558362a90dc4d683ea45a6978): here there is no orientation obstruction on the old edges at all; it is the obligation to fill **all** missing pairs, and to count the resulting pages on all arcs, that fails. It also differs from [the exact three-part omission-mask rigidity](https://github.com/eliottcassidy2000/math/commit/972b92a79c3bf312393a3b26427654f0705773d6), which keeps its prescribed marked carrier. This does not forbid partial-tournament encodings, masked directed books, or orientations in which some old triangles are transitive, and it does not settle either threshold question.

## Replay

Checks all tournament classes through order eight and all triangles in the first four ternary-digit witnesses. The small census is not used in the proof of the bound.

```js
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function stat(A){const n=A.length;let r=0,m=0;const mask=(1<<n)-1;
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u]>>v&1){
  const b=pop(A[v] & (mask^A[u]^(1<<u)));
  if(b)m++;if(b>r)r=b;
 }
 return [r,m];
}
function ext(A,k){const n=A.length;return [...A.map((v,i)=>v+((k>>i&1)<<n)),((1<<n)-1)^k]};
function key(A){let L=A.map((r,i)=>[pop(r),i]).sort((a,b)=>a[0]-b[0]).map(x=>x[1]),best=Infinity;
 function rec(k,c){if(c>=best)return;if(k===L.length){best=c;return;}
 for(let i=k;i<L.length&&pop(A[L[i]])===pop(A[L[k]]);i++){
  [L[i],L[k]]=[L[k],L[i]];let x=0;for(let j=0;j<k;j++)x=(x<<1)|(A[L[j]]>>L[k]&1);
  rec(k+1,c+x*2**((L.length*(L.length-1)-k*(k+1))/2));
  [L[i],L[k]]=[L[k],L[i]];
 }}
 rec(0,0);return best;
}
const counts=[0,1,1,2,4,12,56,456,6880];let family=[[0]],large=[];
for(let n=1;n<=8;n++){
 if(family.length!==counts[n])throw Error("isomorphism census");
 const B=new Map(); let found4=0, found3=0;
 for(const A of family){const [r,m]=stat(A);B.set(r,Math.max(B.get(r)??0,m));if(r&&m>(2*r-1)*n)found4++;if(r&&m>(4*r-3)*n)throw Error('linear support bound');if(r===1&&m>3*Math.floor(n/3))throw Error('cap-one support');if(r&&m===n*(n-1)/2&&n>4*r-1)found3++;}
 large.push([n,[...B].sort((a,b)=>a[0]-b[0]),found4,found3]);
 if(n<8){const F=new Map();for(const A of family)for(let k=0;k<1<<n;k++){const C=ext(A,k),j=key(C);if(!F.has(j))F.set(j,C);}family=[...F.values()];}
}
console.log(large);
for(let d=1;d<=4;d++){
 const M=3**d,D=Array.from({length:2**d},(_,a)=>Array.from({length:d},(_,i)=>(a>>i&1)*3**i).reduce((x,y)=>x+y,0));
 if(D.some(x=>D.some(y=>x!==y&&D.some(z=>x+y===2*z))))throw Error('digit AP');
 const E=[new Map(),new Map(),new Map()];
 const reg=(i,x,y)=>{const k=x+','+y;if(E[i].has(k))throw Error('duplicate triangle edge');E[i].set(k,0)};
 for(let x=0;x<M;x++)for(const a of D){reg(0,x,x+a);reg(1,x+a,x+2*a);reg(2,x,x+2*a);}
 let tri=0;
 for(let x=0;x<M;x++)for(let y=0;y<2*M;y++)if(E[0].has(x+','+y)){
  for(let z=0;z<3*M;z++)if(E[1].has(y+','+z)&&E[2].has(x+','+z)){
   for(const [i,u,v] of [[0,x,y],[1,y,z],[2,x,z]]){const k=u+','+v;E[i].set(k,E[i].get(k)+1);}tri++;
  }
 }
 if(tri!==M*D.length||E.some(H=>[...H.values()].some(v=>v!==1)))throw Error('book-one test');
}
console.log('four digit constructions checked');
```
