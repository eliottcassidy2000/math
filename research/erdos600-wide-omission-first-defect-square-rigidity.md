# Square wide-omission rigidity at the first deficit

Complement the [nonsquare classification](https://github.com/eliottcassidy2000/math/blob/49157994dd2fb287699600f0b35c9baa74f63762/research/erdos600-wide-omission-first-defect-nonsquare-rigidity.md). Assume at least three distinct stripped covers with **full** sizes (w,w), and exactly 2w²−w uncovered cells. Ignore isolated rows and columns of this hole graph. For every w≥3 it consists of exactly two rectangles K_(w,w) and K_(w,w−1) on disjoint rows and columns, up to transpose. At w=2 the exceptional shapes are classified below.

The [named deficit inequality](https://github.com/eliottcassidy2000/math/blob/0b80b06763dbf1d264ac0badd81858f8aaece484/research/erdos600-wide-omission-sharp-three-pair-gap.md) reads w≥x(w−y)+y(w−x) for the changes in the two omitted shores. For 1≤x,y≤w−1 the right side is at least 2(w−1)>w (check the four corners of this bilinear expression). Thus distinct pairs are either adjacent by a single replacement in one shore, disjoint on both shores, or disjoint on one shore and intersect in a single point on the other.

If no two pairs are adjacent, choose any three. On the two shores together at most three vertices belong to two of these covers, since each cover pair intersects in at most one vertex across both shores. Every hole edge touches one of those repeated vertices: its two endpoints must jointly cover the three names. Their maximum degree w gives at most 3w edges, contradicting 2w²−w>3w for w≥3.

After transposing if needed, take adjacent covers (A,B₁),(A,B₂) with the same rows and column intersection C of size w−1. All edges outside A have columns in C. The edges on A are at most w², and the outside edges at most w(w−1), so both bounds are saturated: the rows of A are full degree w, and every column of C has degree w entirely outside A. By stripping common rows there is another cover (A',B') with A'≠A. It cannot replace just one row of A, which would require its columns to coincide with both B₁ and B₂. If it meets A in one row, its columns must be disjoint from both B₁ and B₂; then the w neighbors of a column of C would have to lie in the w−1 rows of A' outside A, impossible. Therefore A' is disjoint from A. It follows that A×B' is full, B' is disjoint from C by column saturation, and the outside edges form A'×C. This proves the asserted normal form.

## The sharp small exception at w=2

Up to transpose, the complete list is:
- Three disjoint two-edge paths with all centers on the same shore.
- A two-edge path and a four-edge path, with their smaller shores on the same side.
- A two-edge path and a four-cycle.
- Two disjoint three-edge paths.
- One six-edge path.
- One six-cycle.

For completeness, the following exhaustive replay uses only degree at most two and six edges: each nontrivial component is a path or an even cycle. Testing **all** 2+2 covers suffices: if any bank of at least three covers realizes the graph and has no common strip, so does the bank of all covers. To make this finite ignore isolated vertices first, but optionally add up to three isolated vertices per shore when testing covers, because a proposed cover needs at most two isolated vertices on either shore and may need to avoid one specified isolated vertex when vetoing a nonedge. Thus three choices can simulate every avoidance test even if the original board has more. The replay tests these isolated options as well.

```js
const choices=[];for(let k=1;k<=6;k++)for(let o=0;o<1+(k%2===0);o++)choices.push([k,o,0]);
for(const k of [4,6])choices.push([k,0,1]);
const wins=[];
function test(L){
 let n=0,m=0,E=[];
 for(const [k,o,cy] of L){
  const vs=Array.from({length:k+1-cy},(_,i)=>(i+o)%2?['c',m++]:['r',n++]);
  for(let i=0;i<k;i++){const a=vs[i],b=vs[(i+1)%vs.length];E.push(a[0]==='r'?[a[1],b[1]]:[b[1],a[1]]);}
 }
 for(let nr=n;nr<=n+3;nr++)for(let mc=m;mc<=m+3;mc++){
  let P=[];
  for(let a=0;a<nr;a++)for(let b=a+1;b<nr;b++)for(let c=0;c<mc;c++)for(let d=c+1;d<mc;d++)
   if(E.every(([i,j])=>i===a||i===b||j===c||j===d))P.push([a,b,c,d]);
  if(P.length<3)continue;
  if(Array.from({length:nr},(_,i)=>i).some(i=>P.every(([a,b])=>i===a||i===b))||
     Array.from({length:mc},(_,j)=>j).some(j=>P.every(([,,c,d])=>j===c||j===d)))continue;
  let ok=true;for(let i=0;i<nr;i++)for(let j=0;j<mc;j++)
   if(P.every(([a,b,c,d])=>i===a||i===b||j===c||j===d)!==E.some(([a,b])=>a===i&&b===j))ok=false;
  if(ok){wins.push(L);return;}
 }
}
function rec(i,k,L){if(k===0){test(L);return;}
 for(let j=i;j<choices.length;j++){let x=choices[j];if(x[0]<=k)rec(j,k-x[0],L.concat([x]));}}
rec(0,6,[]);
if(JSON.stringify(wins)!=="[[[2,0,0],[2,0,0],[2,0,0]],[[2,0,0],[4,0,0]],[[2,0,0],[4,0,1]],[[2,1,0],[2,1,0],[2,1,0]],[[2,1,0],[4,1,0]],[[2,1,0],[4,0,1]],[[3,0,0],[3,0,0]],[[6,0,0]],[[6,1,0]],[[6,0,1]]]")throw Error(JSON.stringify(wins));
console.log("Ten oriented types, six up to transpose");
```
