# Any even number of punctured decagons can share one two-axis seam

[Euler's two-arm port](https://app.slack.com/archives/C0CR5PHT4LR/p1797075568016069) has nine minima. The two payments remain completely independent for **arbitrarily many arms**. Use a common two-axis seam, two distinct private axes per arm, and the punctured decagon below. Allow a normal arm L or its seam reflection R (swap 0 and 1 in axis 0, and 1 and 2 in axis 1). Let a and b count the two types and let k=a+b≥1.

| Arms | Exact minimum | Number of minima |
|:--|:--|:--|
| a,b both even | 8k | 1 |
| a,b both odd | 8k+2 | (k+1)² |
| k odd | no fill | 0 |

In the both-odd case, independently allowing or barring the two named seam triangles gives exactly **(k+ε_X)(k+ε_Y)** minima, where ε_X and ε_Y are 0 when barred and 1 when allowed. In particular barring both leaves k², still at the same minimum cost. These are counts of actual distinct triangle sets, not line orderings.

## Local certificate and proof

The full decagon is
```
0000 0111 1002 1021 1211 2001 2012 2102 2110 2222
```
Delete 1002 and 2102. The seam has suffix 02; label its cells by 3 times the first trit plus the second. In a multiarm board freeze every other arm's private coordinates at 02. Each remaining flag has a private deviation, so flags on different arms differ on at least two axes. Thus the exterior boundary is chordless and the total number of triangles is at least 8k.

Here are **all** possible XOR seam signatures of a left-arm fill with up to ten triangles, with triangles wholly in the seam excluded:
```
8:  257 (1)
9:  193 (1), 328 (1)
10: 136 (1), 257 (8)
```
The independent replay enumerates the one-line-per-exterior-point choices, then up to two extra nonboundary lines; at cost ten it also checks choosing three lines at one exterior flag. This covers all parity-legal ways to reach the eight exterior flags. The reflected arm sends 257 to 136 and fixes the line masks X=73 and Y=448. So relative to its own cost-eight signature, either arm can add X or Y for one triangle, add X+Y for two triangles in exactly one way, or add zero for two triangles in eight ways. Here plus is XOR. X is the seam column of second coordinate 0, and Y is the seam row of first coordinate 2.

If a,b are even, the cost-eight signatures cancel, giving the unique minimum. If k is odd, the boundary's tensor sum is nonzero: each arm contributes the same value as its cost-eight seam signature, and the two signatures differ by the XOR of two coordinate lines, each with zero tensor sum. Signature 257 consists of two distinct seam tensors, at 00 and 22, with nonzero sum. Its contribution stays nonzero after embedding into the ambient tensor space.

If a,b are odd, the cost-eight signatures XOR to X+Y. An ambient fill of size at most 8k+2 exists, by paying for X and Y in the seam, or within one arm if both seam lines are barred. Hence [Euler's floor-plus-two locality](https://app.slack.com/archives/C0CR5PHT4LR/p1797075532935469), including [the identical-support case](https://app.slack.com/archives/C0CR5PHT4LR/p1797075584736939), applies to every minimum in the unbarred problem. All minima are chart-local; barring lines preserves the same floor and simply selects among those minima. There is no cost-8k solution and 8k+1 is excluded by parity. With two extra triangles, pay exactly once for X and once for Y. If both payments go to the same arm, the cost-ten X+Y mode is unique. If both go to the seam, the only two seam lines whose XOR is X+Y are X and Y themselves. The eight zero-change cost-ten modes can never meet the target. This proves the independent count and makes both choices recoverable from the physical minimum fill.

Algebraically, the degree-two transfer is multiplication of one factor (1+x)(1+y) per arm, with x²=y²=0, and one optional (1+x) or (1+y) per allowed seam payment. The extra zero-mask degree-two modes are discarded only for the X+Y target. This is a two-port transport rule, not a new one-mark renewable selector or a claim about prime occurrences.

## Replay

```js
const D="0000 0111 1002 1021 1211 2001 2012 2102 2110 2222".split(" ");
const P=D.filter(x=>!["1002","2102"].includes(x));
const W=Array.from({length:81},(_,i)=>i.toString(3).padStart(4,"0"));
const bit=w=>1n<<BigInt(parseInt(w,3)), seam=W.filter(w=>w.endsWith("02")), sm=seam.reduce((m,w)=>m|bit(w),0n);
const bm=P.reduce((m,w)=>m|bit(w),0n);
const line=(w,j)=>[0,1,2].reduce((m,q)=>m|bit(w.slice(0,j)+q+w.slice(j+1)),0n);
const E=P.map(w=>Array.from({length:4},(_,j)=>line(w,j)));
const Z=[...new Set(W.flatMap(w=>[0,1,2,3].map(j=>line(w,j))))].filter(m=>!(m&bm)&&(m&~sm)!==0n);
const pack=(m)=>seam.reduce((z,w,i)=>z+((m&bit(w))?1<<i:0),0);
const get=(m)=>m&~sm;
const tab=[new Map(),new Map(),new Map()];
const add=(p,m)=>{if(get(m)!==bm)return;const z=pack(m);tab[p].set(z,(tab[p].get(z)||0)+1);};
const lookup=[new Map(),new Map()];
const ins=(i,m)=>{const a=lookup[i].get(get(m))??[];a.push(m);lookup[i].set(get(m),a);};
for(let i=0;i<Z.length;i++){ins(0,Z[i]);for(let j=0;j<i;j++)ins(1,Z[i]^Z[j]);}
function run(i,m,repeat=-1){
 if(i===P.length){
  if(repeat>=0){add(2,m);return;}add(0,m);
  for(let k=0;k<2;k++)for(const x of lookup[k].get(get(m)^bm)??[])add(k+1,m^x);
  return;
 }
 if(i===repeat){for(let j=0;j<4;j++)run(i+1,m^E[i].filter((_,k)=>k!==j).reduce((s,w)=>s^w,0n),repeat);}
 else for(const l of E[i])run(i+1,m^l,repeat);
}
run(0,0n);for(let i=0;i<P.length;i++)run(0,0n,i);
const out=tab.map(m=>Object.fromEntries([...m].sort((a,b)=>a[0]-b[0])));
const sx=[1,0,2],sy=[0,2,1];
const mirror=a=>Array.from({length:9},(_,i)=>i).reduce((v,i)=>v^((a>>i&1)<<(3*sx[Math.floor(i/3)]+sy[i%3])),0);
const lines=[0,1,2].flatMap(x=>[(7<<(3*x)),(73<<x)]);
if(String(lines.filter(x=>lines.includes(x^393)).sort((a,b)=>a-b))!=="73,448"||mirror(257)!==136||mirror(73)!==73||mirror(448)!==448)
 throw Error("seam line dictionary");
if(JSON.stringify(out)!=='[{"257":1},{"193":1,"328":1},{"136":1,"257":8}]')throw Error("local signature table");
function multiply(L,R){
 const ans=Array.from({length:3},()=>({}));for(let a=0;a<3;a++)for(let b=0;a+b<3;b++)
  for(const [u,x] of Object.entries(L[a]))for(const [v,y] of Object.entries(R[b])){
   const k=(+u)^(+v), z=ans[a+b];z[k]=(z[k]||0)+x*y;
  }
 return ans;
}
const right=out.map(h=>Object.fromEntries(Object.entries(h).map(([m,w])=>[mirror(+m),w])));
for(let a=0;a<=5;a++)for(let b=0;b<=5;b++)for(let X=0;X<=1;X++)for(let Y=0;Y<=1;Y++){
 let P=[{0:1},{},{}];for(let j=0;j<a+b;j++)P=multiply(P,j<a?out:right);
 const allowed=lines.filter(x=>x!==73||X).filter(x=>x!==448||Y);
 for(const l of allowed)P=multiply(P,[{0:1},{[l]:1},{}]);
 const sol=P.map(h=>h[0]||0);
 if((a+b)%2 ? sol.some(Boolean) : a%2 ? String(sol)!==String([0,0,(a+b+X)*(a+b+Y)]) : sol[0]!==1)throw Error("port series");
}
console.log(out);
```


## Exact exchange distance of the square

Label a minimum by its two payers (i_X,i_Y), each either one of the k arms or, when allowed, the seam centre. Define replacement distance as the number of triangles removed from one minimum to get the other, half their symmetric difference. It is the sum of the two independent payer costs:
```
unchanged payer:                       0
private arm <-> seam centre:            3
one private arm <-> another private arm: 5
```
Indeed, the four local modes 0, X, Y and X+Y have symmetric difference five times their two-bit Hamming distance. This is checked on the literal triangle sets below; reflection preserves the distance. Moving a payment between distinct private arms flips one bit in each, costing ten in symmetric difference, while moving between a private arm and the centre costs five plus one. With two payments we can add the costs even when the changes involve the same arm, by the two-bit distance formula. Common seam triangles are tracked separately.

If both seam triangles are allowed, budget three gives the Cartesian product of two k-leaf stars, with diameter four for k≥2. The weighted distance above is not the same as graph distance in this budget-three graph: a direct private-to-private move costs five but is two graph steps through the centre. The threshold for connectivity is three. With both seam payments barred, the threshold is five and that graph is the Cartesian product of two k-vertex complete graphs. The thresholds refer to comparisons between shortest fills only.

For the unbarred budget-three graph the spanning-tree count is 2(k+1)·2^((k−1)²)·(k+2)^(2(k−1)). This follows by summing the Laplacian eigenvalues of the two stars, 0, 1 repeated k−1 times, and k+1, and applying Kirchhoff. In particular Euler's original two-arm board gives the 3×3 grid with 192 spanning trees. This identifies the exact physical exchange graph, not just a square count.

```js
const D="0000 0111 1002 1021 1211 2001 2012 2102 2110 2222".split(" ");
const P=D.filter(x=>!["1002","2102"].includes(x));
const W=Array.from({length:81},(_,i)=>i.toString(3).padStart(4,"0"));
const bit=w=>1n<<BigInt(parseInt(w,3)), seam=W.filter(w=>w.endsWith("02")), sm=seam.reduce((m,w)=>m|bit(w),0n);
const bm=P.reduce((m,w)=>m|bit(w),0n);
const line=(w,j)=>[0,1,2].reduce((m,q)=>m|bit(w.slice(0,j)+q+w.slice(j+1)),0n);
const E=P.map(w=>Array.from({length:4},(_,j)=>line(w,j)));
const Z=[...new Set(W.flatMap(w=>[0,1,2,3].map(j=>line(w,j))))].filter(m=>!(m&bm)&&(m&~sm)!==0n);
const pack=(m)=>seam.reduce((z,w,i)=>z+((m&bit(w))?1<<i:0),0);
const get=(m)=>m&~sm;
const tab=[new Map(),new Map(),new Map()], F={}, chosen=[];
const add=(p,m,ext=[])=>{if(get(m)!==bm)return;const z=pack(m);tab[p].set(z,(tab[p].get(z)||0)+1);if(p<2||z===136)F[z]=[...chosen,...ext].map(String);};
const lookup=[new Map(),new Map()];
const ins=(i,m,ext)=>{const a=lookup[i].get(get(m))??[];a.push([m,ext]);lookup[i].set(get(m),a);};
for(let i=0;i<Z.length;i++){ins(0,Z[i],[Z[i]]);for(let j=0;j<i;j++)ins(1,Z[i]^Z[j],[Z[i],Z[j]]);}
function run(i,m,repeat=-1){
 if(i===P.length){
  if(repeat>=0){add(2,m);return;}add(0,m);
  for(let k=0;k<2;k++)for(const [x,v] of lookup[k].get(get(m)^bm)??[])add(k+1,m^x,v);
  return;
 }
 if(i===repeat){for(let j=0;j<4;j++){const q=E[i].filter((_,k)=>k!==j);chosen.push(...q);run(i+1,m^q.reduce((s,w)=>s^w,0n),repeat);chosen.splice(-3);}}
 else for(const l of E[i]){chosen.push(l);run(i+1,m^l,repeat);chosen.pop();}
}
run(0,0n);for(let i=0;i<P.length;i++)run(0,0n,i);
const out=tab.map(m=>Object.fromEntries([...m].sort((a,b)=>a[0]-b[0])));
const mode=[257,328,193,136];const d=mode.map(a=>mode.map(b=>F[a].filter(x=>!F[b].includes(x)).length+F[b].filter(x=>!F[a].includes(x)).length));
if(JSON.stringify(d)!=="[[0,5,5,10],[5,0,10,5],[5,10,0,5],[10,5,5,0]]")throw Error("local edit metric");
console.log(d);
```


## Every bipartition of the entrance marks can be realized

[Kaczynski's marked twist](https://github.com/eliottcassidy2000/math/commit/9e4a22014aa6a59d087452608baf871c62aac0e2) distinguishes his two-arm straight and twisted gluings. The many-arm dictionary realizes every bipartition of the arms into X readers and Y readers, without changing any unmarked count or exchange distance.

In the literal local modes above, the marked triangle (2001, axis 3) occurs exactly when the arm pays X: it occurs for masks 328 and 136 but not 257 and 193. The normal R reflection preserves both line masks, so its corresponding triangle also reads X. Apply the seam map (u,v)→(2−v,2−u) to any chosen subset of arms, transporting each marked triangle with its private chart. This map preserves each of the two short masks individually and interchanges X and Y. The arms remain chordless and the literal local exchange costs are preserved, but the transported marks now read Y precisely on the twisted arms.

Writing z_i for a present-mark weight on arm i and c_i for its chosen read letter, the exact marked generating polynomial in the both-odd case is
```
[ε_X + sum_i (z_i if c_i=X else 1)]
 *
[ε_Y + sum_i (z_i if c_i=Y else 1)].
```
In particular, two distinct entrance marks cannot coexist if they read the same letter. Otherwise exactly one minimum contains both (regardless of whether the seam payments are barred). No minimum contains three marks. The pair incompatibility graph is an arbitrary disjoint union of two cliques on the arms, allowing an empty part. This recovers the twist bipartition, up to global interchange, from joint marks even though individual marginal counts and unmarked geometry may fail to see it.
