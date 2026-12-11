# Frankl 161: all seven-active-column witness graphs are excluded

In the antichain, no-triple, seven-edge projection with exactly two degree-77 witnesses and projected ground size at least 14, the [previous upper bound was seven active exterior columns](https://github.com/eliottcassidy2000/math/blob/4ad7b02ea82ad227e4bd8afdb24e1de2a0d16221/05-knowledge/results/nemenyi_frankl161_four_matching_edges_excluded_20261211.md). **The bound drops to six.** The proof uses an exhaustive exact integer certificate on small graphs and inactive-trace groups. It does not exclude this entire projection branch or raise the universal lower bound.

## 1. Seven-column graph census

With \(g\) projected columns and \(L\) nonempty exterior edge unions, the forced three-layer table and antichain shell leave each witness a budget \(s=78-g-2L\); thus \(L\le32\). The shell is disjoint from the edge table (at least two inactive exterior coordinates). A spanning inclusion-minimal edge cover has at most five edges, and is a star forest. Relabel its components by size, enumerate every extra edge, and stop whenever the union count exceeds 32. This tests every graph on seven nonisolated exterior vertices, possibly several times. A vertex in more than 25 edge-union masks is also impossible, since all three witness traces occur on each mask.

After this screen there are 42 anchored charts. The only chart with \(L=15\) has a two-edge path and two disjoint edges. We do not need isomorphism reduction for the other charts.

## 2. Cheap/expensive budget and forced signatures

Let \(X\) be the exterior masks outside \(\mathcal L\cup\{V\}\) common to the two singleton witness fibers. Let \(c,z\) count cheap (exterior co-singleton) and expensive masks in \(X\). As above, \(c+2z\le s\), and the witness-bearing extras number at most \(2s-z\): each expensive mask forces one extra doubly marked row.

A nonordinary witness-free row containing an edge is itself in \(X\), giving at most \(c+z\). At most \(L-|E|+2\) are ordinary: empty, an edge union of rank at least three, or the full exterior. All others have independent active trace; let their number be \(B\). Combining the bounds, the projected row count is at most
\[
N_{\rm cap}=159-g-|E|+c+B.
\]

Each rank-at-least-three independent row \(A\) imposes the signature
\[
 T(A)=\{A\cup e:e\in\mathcal L\}\setminus(\mathcal L\cup\{V\})
\]
in \(X\), where the symbol \(e\) ranges over *all edge unions*, not just edges. These outputs have the same inactive trace as \(A\). For a fixed inactive trace, enumerate the union of signatures of any chosen independent rows, rejecting a union whose cheap count plus twice its expensive count exceeds \(s\). For each attainable mask union keep the number of row signatures it covers. Drop unused masks: the union of signatures of all actual independent rows is one of the attainable unions. The options only depend on the size of the inactive trace, so a knapsack combines the \(\binom{g-9}{r}\) copies of size \(r\). All signatures in this census are nonempty, so at most \(s\) nontrivial copies of any size are needed. The resulting table stores the best \(B\) for each number \((c_0,z_0)\) of cheap and expensive masks required by these signatures. Extra cheap masks are allowed by ranging over \(c_0\le c\le\min(g-2,s-2z_0)\). Any actual family satisfies the corresponding bounds, without assuming arbitrary signature-compatible rows can coexist.

## 3. A vertex charge breaks the last ties

Whenever \(N_{\rm cap}\ge154\), the slack \(\delta=N_{\rm cap}-154\) bounds the combined misses from ordinary witness-free rows and nonordinary edge-containing witness-free rows. Let \(l_a\) be the number of edge-union masks containing an active vertex \(a\), and \(d_a\) its graph degree. The three-layer table and shell force \(3l_a+g\) incidences of \(a\); the ordinary witness-free pool has \(l_a-d_a+1\) containing it. All but at most one of the \(c\) cheap exterior masks contain \(a\); their two singleton rows are forced and their witness-free rows are present except as charged to the same slack. Thus the point degree is at least
\[
 4l_a-d_a+g+3c-2-\delta
 =4l_a-d_a+2g+2c+|E|-7-B.
\]
Ignoring the expensive masks in this lower bound only makes the test weaker.

The exact certificate checks every \(14\le g\le78-2L\). No chart reaches 154 except the \(L=15\) chart, and every state in that chart that reaches 154 forces a degree of at least 79, above the unmarked cap 76.

| Edge unions \(L\) | Anchored charts | Largest row cap before degree charge | Smallest forced degree among states reaching 154 |
|--:|--:|--:|--:|
| 15 | 1 | 158 | 79 |
| 19 | 1 | 152 | not reached |
| 23 | 8 | 153 | not reached |
| 25 | 4 | 152 | not reached |
| 27 | 4 | 150 | not reached |
| 29 | 24 | 145 | not reached |

## Standalone exact certificate (Node.js)

~~~js
function forests(n){
 const out=[];
 function go(left,min,L){
  if(!left){const E=[];let i=0;for(const q of L){for(let j=1;j<q;j++)E.push((1<<i)|(1<<(i+j)));i+=q;}if(E.length<=5)out.push(E);return;}
  for(let q=min;q<=left;q++)go(left-q,q,[...L,q]);
 }
 go(n,2,[]);return out;
}
function list(n,cap,fn){
 let cnt=0,max=0;
 for(const E of forests(n)){
  const J=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!E.includes((1<<i)|(1<<j)))J.push((1<<i)|(1<<j));
  const expand=(L,e)=>{const U=new Set(L);for(const a of L)U.add(a|e);return [...U];};
  let L=[0];for(const e of E)L=expand(L,e);
  const scan=(i,L,A)=>{
   if(L.length>cap+1)return;cnt++;max=Math.max(max,E.length+A.length);
   if(fn)fn([...E,...A],L);
   for(let j=i;j<J.length;j++)scan(j+1,expand(L,J[j]),[...A,J[j]]);
  };
  scan(0,L,[]);
 }
 return [n,cnt,max];
}

function best(g,E){
 const R=g-9,all=127;
 const L=new Set([0]);for(const e of E)for(const a of [...L])L.add(a|e);L.delete(0);
 const s=78-g-2*L.size;
 if(s<0)return [-1,Infinity];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 const bp=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
 let D=new Map([[0,0]]),optCount=0;
 for(let r=0;r<=R;r++){
  let cheap=0n;for(let j=0;j<=all;j++)if(pop(j)+r===g-3)cheap|=1n<<BigInt(j);
  const counts=m=>[bp(m&cheap),bp(m&~cheap)],cost=m=>{const [c,z]=counts(m);return c+2*z};
  const signatures=new Map();
  for(let a=0;a<=all;a++)if(pop(a)+r>=3&&!E.some(e=>(a&e)===e)){
   let t=0n;for(const e of L){const y=a|e;if(!(r===0&&L.has(y))&&!(r===R&&y===all))t|=1n<<BigInt(y);}
   if(!t)throw Error("unexpected empty signature");
   if(cost(t)<=s)signatures.set(t,(signatures.get(t)??0)+1);
  }
  if(!signatures.size)continue;
  const options=new Map([[0,0]]),U=new Set([0n]);
  for(const t of signatures.keys())for(const x of [...U]){
   let m=t|x;if(cost(m)<=s)U.add(m);
  }
  optCount+=U.size;
  for(const m of U){
   const [c,z]=counts(m);let b=0;for(const [t,v] of signatures)if((t&m)===t)b+=v;
   const k=c*64+z;options.set(k,Math.max(options.get(k)??0,b));
  }
  for(let j=0;j<Math.min(choose(R,r),s);j++){
   const N=new Map(D);
   for(const [k,b] of D)for(const [l,w] of options){
    const k1=k+l,c=Math.floor(k1/64),z=k1%64;
    if(c+2*z<=s)N.set(k1,Math.max(N.get(k1)??0,b+w));
   }
   D=N;
  }
 }
 let cap=-1, low=Infinity;
 const vertexConstant=Math.max(...Array.from({length:7},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length));
 for(const [k,b] of D){const c=Math.floor(k/64),z=k%64,cmax=Math.min(g-2,s-2*z);
  for(let C=c;C<=cmax;C++){
   const rows=159-g-E.length+C+b; cap=Math.max(cap,rows);
   if(rows>=154)low=Math.min(low,vertexConstant+2*g+2*C+E.length-7-b);
  }
 }
 return [cap,low];
}

const D={};
const S=list(7,32,(E,U)=>{
 if(Array.from({length:7},(_,i)=>U.filter(m=>m>>i&1).length).some(x=>x>25))return;
 const L=U.length-1, r=D[L]??[0,0,Infinity];
 r[0]++;
 for(let g=14;g<=78-2*L;g++){
  const [cap,low]=best(g,E);
  if(cap>=154&&low<=76)throw Error(JSON.stringify({E,g,cap,low}));
  r[1]=Math.max(r[1],cap);r[2]=Math.min(r[2],low);
 }
 D[L]=r;
});
console.log(S,D);
~~~
