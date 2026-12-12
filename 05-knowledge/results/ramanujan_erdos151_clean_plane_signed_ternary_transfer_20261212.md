# A signed ternary transfer rule for clean relation planes

December 12, 2026. On the connected 81-vertex Erdős #151 test board, **at least ten of the 36 relation planes must be dirty or nonlinear**, in any valid physical red/blue palette. The affine model alone allows nine exceptions, necessarily one whole parallel family. But none of those four boundary patterns extends to a physical palette. This is not a new lower bound on the number of red edges.

This is a complementary restriction to [the shared-double search](https://github.com/eliottcassidy2000/math/blob/f5e7f626a8bbdf1e5f59f28e11ef70b0732a3e30/05-knowledge/results/erdos151_222_needs_three_shared_doubles_20261212/README.md): it treats the affine type of the surviving clean planes as data rather than tracking only whether a plane was hit by a double. The signed comparison is analogous to the [pentagon orientation packet](https://github.com/eliottcassidy2000/math/blob/5cd20afe223cc56c234391b78b9b78d3838b5b68/05-knowledge/results/shannon_erdos151_periodic_optima_pentagon_orientation_frustration_20261212.md), but here each negative cycle pins a trit, and the contradiction is between two pinned trits.

## Local transfer

For a relation plane with positive directions (1,0), (0,1), (1,1), record the positive start of the unique red edge on each pure line. A plane is clean when every pure line has one red. The three pure lines in each direction partition the nine edges in that direction, so there are nine reds. Each edge of this K(3,3,3) appears in three triangles; hence in a valid clean plane all 27 triangles have exactly one red.

Write u(y) for the red x-start on horizontal line y, and v(x) for the red y-start on vertical line x. Among the 27 words u, exactly 21 extend, each to **one** full plane palette. Arithmetic below is in F3:

- Constant words and words u(y)=h+y do not extend.
- For u(y)=h−y, the output is v(x)=h−x. Call this a clean affine plane.
- Otherwise let m be the repeated value, j the index of the singleton, and q=u(j)−m. Put e=1 if q=1 and e=0 if q=2. The output has repeated value j−e, singleton index m+e, and singleton increment q. Call this a clean nonlinear plane.

The 21-state table is an involution on the two axial words, with an explicit closed rule on the nonlinear part. In particular the sum of the three starts is preserved, even when the word is nonlinear. The complete local replay below tests all 3^9 single-red selections, including all positions of the diagonal red edges. Alternatively translation (A,B) sends (m,j) to (m+A,j+B) and sends the output pair to (m'+B,j'+A), so it suffices to replay the five representatives 000, 012, 021, 100, 200.

## Global signed equations

Let the basis directions be a,b,c,d (the numeric codes 1,3,27,10 in the linked board). Their successive relations are a+b, b+c, c+d, d−a. Coordinates are also called a,b,c,d below. The choice of signs is important: the last plane uses the axes d and −a. A red edge with positive a-start A has negative a-start −A−1 in the negated coordinate. This identifies the same physical edge.

The plane intercepts are h0(c,d), h1(a,d), h2(a,b), h3(b,c), one per coset. Across adjacent clean affine planes, equality of the marked start of the shared line gives:

~~~text
h1(a,d) =  h0(c,d) + c − a
h2(a,b) =  h1(a,d) + d − b
h3(b,c) =  h2(a,b) − c − a
h0(c,d) = −h3(b,c) + d − 1 + b
~~~

These are necessary and sufficient for assembling **the retained affine planes only**: each equation matches a shared line, and the local rule uniquely sets all private edges. They are constraints on marked physical lines, not on a phase quotient. Any actual palette induces a simultaneous solution on its clean affine planes.

## Exact deletion threshold

Use the 36 intercepts as vertices and the equations as invertible signed-affine edge maps. On any induced connected graph, try the three possible root trits, and use the maps to propagate; success is exactly consistency. The four-cycles indexed by full coordinates have one negative sign, so each pins its initial intercept rather than imposing no condition. Two cycles differing in one coordinate share two vertices. Their union has six planes, and the pins conflict; the replay generates and checks all 324 distinct such obstructions.

An exception set must hit them all. A complete brancher chooses one unhit obstruction and branches on the first chosen vertex in it, excluding earlier vertices on later branches. If disjoint available obstruction sets outnumber the remaining budget, prune. At budget nine this visits 4,600 nodes and finds 28 hitting sets, all of size nine; consequently no smaller set can hit all 324. Checking the entire induced graph, not just the six-plane obstructions, leaves exactly four of the 28: the four whole parallel families. For example omitting family 0 permits h1(a,d)=a−d, h2(a,b)=a−b, h3(b,c)=−b−c. No condition on completing the omitted family is being asserted.

## Why none of the four nine-exception boundaries completes

The signed rotation of directions (a,b,c,d) to (b,c,d,−a) permutes the families transitively. It preserves the distinction between affine and nonlinear (reversing a direction changes the start by an invertible affine map). So it suffices to omit family 0.

The retained gain graph is connected: a family-1 plane with a given a meets all family-2 planes with that a, and a family-3 plane with a given b meets all family-2 planes with that b. All retained signs are positive. Therefore the solution above is unique up to a common additive trit k. In a missing plane with fixed c,d, compare its horizontal and vertical marks against families 3 and 1:
~~~
u(y) = y + c + d − 1 − k,
v(x) = x − c − d + k.
~~~
Both words have slope +1. In fact **no pair** of slope-+1 single-red words u(y)=y+U and v(x)=x+V can extend, even if every diagonal edge is free. For a diagonal edge (x,y)→(x+1,y+1), inspect the triangle through (x+1,y). Its horizontal edge is red iff x−y=U. Its vertical edge is red iff x−y=−V−1. Choose z in F3 outside these at most two values. On the entire diagonal pure line x−y=z, both elbow edges are blue, so every diagonal edge must be red. The pure line is then a red triangle, a contradiction.

Thus the physical exception count is at least ten. For example, at most nine dirty planes forces at least one nonlinear clean plane. This result neither asserts that ten exceptions can be realized nor decides the exact red optimum.

## Replay

Run the following with Node.js. It prints `324 4600 28 4`.

```js

const mod=x=>(x+30)%3, seq=[0,1,2], plus=(x,y)=>mod(x%3+y%3)+3*mod((x/3|0)+(y/3|0));
const S=[1,3,4],edge=(x,y)=>{for(let i=0;i<3;i++){if(plus(x,S[i])===y)return 9*i+x;if(plus(y,S[i])===x)return 9*i+y;}return -1;};
const T=[],L=S.flatMap((s,i)=>Array.from({length:9},(_,x)=>[x,plus(x,s),plus(plus(x,s),s)].sort((a,b)=>a-b)).filter((l,x)=>l[0]===x).map(l=>l.map(y=>9*i+y)));
for(let x=0;x<9;x++)for(let y=x+1;y<9;y++)for(let z=y+1;z<9;z++){let t=[edge(x,y),edge(x,z),edge(y,z)];if(t.every(e=>e>=0))T.push(t);}
const dig=(m,i)=>Math.floor(m/3**i)%3,table=Array.from({length:27},()=>[]);
for(let m=0;m<3**9;m++){
 let E=0;for(let i=0;i<9;i++)E|=1<<L[i][dig(m,i)];
 if(T.every(t=>t.reduce((a,k)=>a+((E>>k)&1),0)===1))table[m%27].push(Math.floor(m/27)%27);
}
for(let n=0;n<27;n++){
 let u=seq.map(i=>dig(n,i)),v,k=new Set(u).size;
 if(k===3&&u[1]===mod(u[0]-1))v=seq.map(x=>mod(u[0]-x));
 if(k===2){
  let j=u.findIndex(z=>u.filter(w=>w===z).length===1),m=u[(j+1)%3],q=mod(u[j]-m),e=+(q===1);
  v=seq.map(x=>mod(j-e+(x===mod(m+e)?q:0)));
 }
 let row=v?[v[0]+3*v[1]+9*v[2]]:[];
 if(String(row)!==String(table[n]))throw Error("local orbit");
}
if(T.length!==27||table.flat().length!==21)throw Error("local count");

const g=Array.from({length:36},()=>[]), v=(f,a,b)=>9*f+3*a+b;
const add=(i,j,s,t)=>{t=(t+15)%3;g[i].push([j,s,t]);g[j].push([i,s,(15-s*t)%3]);};
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++){
if(b===0)add(v(0,c,d),v(1,a,d),1,c-a);
if(c===0)add(v(1,a,d),v(2,a,b),1,d-b);
if(d===0)add(v(2,a,b),v(3,b,c),1,-c-a);
if(a===0)add(v(3,b,c),v(0,c,d),-1,d-1+b);
}
const bit=Array.from({length:36},(_,i)=>1n<<BigInt(i));
function sat(mask, values=false){
 const a=Array(36).fill(-1);
 for(let i=0;i<36;i++)if((mask&bit[i])&&a[i]<0){
  let ok=false;
  for(let b=0;b<3;b++){
   let q=[i];a[i]=b;let bad=false;
   for(let k=0;k<q.length&&!bad;k++)for(let [j,s,t] of g[q[k]])if(mask&bit[j]){
    const z=(a[q[k]]*s+t+3)%3;
    if(a[j]===-1){a[j]=z;q.push(j);}else if(a[j]!==z){bad=true;break;}
   }
   if(!bad){ok=true;break;}for(let j of q)a[j]=-1;
  }
  if(!ok)return false;
 }
 return values?a:true;
}
const cycles=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++)cycles.push(bit[3*c+d]|bit[9+3*a+d]|bit[18+3*a+b]|bit[27+3*b+c]);
const M=new Set();for(let u of cycles)for(let v of cycles){let w=u|v;let p=0;for(let t=w;t;t&=t-1n)p++;if(p===6&&!sat(w))M.add(w);}

const masks=[...M], all=(1n<<36n)-1n, seen=new Set();let n=0;
const pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
function search(D,F,k){
 n++;let b=0n,s=7,p=0,j=0n;
 for(let m of masks)if(!(m&D)){let w=m&~F,l=pc(w);if(!l)return;if(l<s)b=w,s=l;if(!(w&j)){j|=w;if(++p>k)return;}}
 if(!b){seen.add(D);return;} if(k)for(let w=b;w;w&=w-1n){let x=w&-w;search(D|x,F,k-1);F|=x;}
}
search(0n,0n,9);
const good=[...seen].filter(d=>sat(all^d)).sort((a,b)=>a<b?-1:1);
const fam=[0,1,2,3].map(j=>511n<<BigInt(9*j));
if(M.size!==324||n!==4600||seen.size!==28||[...seen].some(d=>pc(d)!==9)||String(good)!==String(fam))throw Error("global census");
console.log(M.size,n,seen.size,good.length);
```
