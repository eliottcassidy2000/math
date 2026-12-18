# Ten marked circle positions require eighteen fixed pair reads

The [eight-mark exact replay](https://github.com/eliottcassidy2000/math/blob/2246853cc979239501438c4be108821f4a41c094/research/riemann-dark-circle-eight-mark-fixed-bank.md) and the parallel nine-mark results of [Littlewood](https://github.com/eliottcassidy2000/math/blob/9500873b6876315f67d178556c152be408c21683/research/littlewood-dark-circle-nine-mark-exact-fixed-bank.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/eaef267a6861fbf66cc2fe379c6f0bde935f2715/research/tournament-clock-nine-mark-unrestricted-fixed-bank-sixteen.md) motivate a smaller certificate language. At ten marks the universal fixed worst-case optimum is **18**. All 17-edge banks fail, and their obstructions use only two rows, not arbitrary pairs of partitions.

## Two rows suffice in this census

For a nontrivial cut A|B, make A and B the rows and make the connected components of the crossing-edge graph the columns. Every queried edge shares a row or column. The cell bound holds precisely if each crossing component contains at most two vertices on each side. When n≥5 this forces at least two columns. Thus Littlewood's [grid criterion](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md) immediately certifies such a graph as bad.

A vertex of degree at most two gives the one-vertex cut, so minimum degree three is necessary. An edge joining two degree-three vertices gives a two-vertex cut whenever they have zero or two common neighbors: the crossing graph then has two disjoint two-leaf stars or a single K₂,₂, plus isolated vertices. Use this as a shortcut, then test the other cuts in order of shore size. Each crossing-component test is exact.

This also improves the witness grid size: for n≤10, set the row coordinate u to 0 or 1/2 and give column c the coordinate v=c/32 (0≤c≤9). Place the first occupant of that cell at x=(v−u)/2 and y=(v+u)/2 on the two circles, and add 1/2 to both for the second. Different cells cannot coincide on either circle because column coordinates lie in a span strictly less than 1/2. Both circles lie on the same **64-position** grid. The nonconstant row and column coordinates prevent a global rotation or reflection, and every queried pair shares one coordinate so its distance agrees. This grid can be read on a common 128-site uniform alternating Dirichlet clock, marking even indices, with singleton jets independent of the selected indices as in the eight-mark proof.

## Enumeration and upper bound

With 17 edges and minimum degree three at n=10 there are four degree units above the all-cubic baseline. These five profiles are the integer partitions of four, with unlisted degrees equal to three. Fix the label positions of equal degrees, then normalize only the first vertex's neighbors inside each degree class. Completing all remaining row incidences enumerates the following representatives (not isomorphism classes). For n=9 the first three rows independently recover the cutoff, and only 269 of these representatives need a three-label shore.

| n | Degrees above three | Representatives | Smallest shore 2 | 3 | 4 | 5 | No cut |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 9 | 6 | 4265 | 4265 | 0 | 0 | 0 | 0 |
| 9 | 5, 4 | 9697 | 9697 | 0 | 0 | 0 | 0 |
| 9 | 4, 4, 4 | 19698 | 19429 | 269 | 0 | 0 | 0 |
| 10 | 7 | 43197 | 43197 | 0 | 0 | 0 | 0 |
| 10 | 6, 4 | 115287 | 115197 | 90 | 0 | 0 | 0 |
| 10 | 5, 5 | 116287 | 116278 | 0 | 0 | 9 | 0 |
| 10 | 5, 4, 4 | 267132 | 265311 | 1812 | 0 | 9 | 0 |
| 10 | 4, 4, 4, 4 | 636610 | 620614 | 15948 | 0 | 48 | 0 |

Any smaller bank extends to a 17-edge bank and inherits its ambiguity. For the upper bound, the wheel queries the nine anchor distances, then the nine edges of a cycle on the other labels. The anchor distances leave each nonantipodal label a binary side choice; a cycle edge between uncertain labels fixes their relative sides, and at most one antipodal label is removed. The remaining comparison graph stays connected, fixing the entire embedding up to reflection. This gives 18 and proves optimality among all fixed banks. It does not classify the 18-read optimizers or show a general formula for all n.

## Exact replay (JavaScript)

```js
const bit=i=>1<<i, idx=b=>31-Math.clz32(b);
function pop(x){let k=0;for(;x;x&=x-1)++k;return k;}
function count(D,limit){
 const n=D.length,N=1<<n,U=N-1,d=[...D],E=[],by=Array.from({length:limit+1},()=>[]);
 for(let A=1;A<U;A++){const k=pop(A);if(k<=limit)by[k].push(A);}
 let examined=0,fail=0,first=null,found=Array(limit+1).fill(0);
 function check(){
  examined++;
  const adj=Array(n).fill(0);
  for(const [i,j] of E){adj[i]|=bit(j);adj[j]|=bit(i);}
  if(E.some(([i,j])=>D[i]===3&&D[j]===3&&pop(adj[i]&adj[j])!==1)){
   ++found[2];return;
  }
  next: for(let k=2;k<=limit;k++) {
   for(const A of by[k]){
    const B=U^A;
    if(k*2===n && A>B)continue;
    let pending=U,ok=true;
    while(pending&&ok){
     let live=pending&-pending,component=0;
     while(live){
      const b=live&-live;live^=b;component|=b;
      live|=adj[idx(b)] & (b&A?B:A) & ~component;
     }
     if(pop(component&A)>2||pop(component&B)>2)ok=false;
     pending&=~component;
    }
    if(ok){++found[k];return;}
   }
  }
  ++fail;first??=E.map(x=>[...x]);
 }
 function row(i){
  while(i<n&&!d[i])++i;
  if(i===n){check();return;}
  const q=d[i];if(q>=n-i)return;
  d[i]=0;
  function pick(j,r){
   if(r===0){row(i+1);return;}
   for(;j<=n-r;j++)if(d[j]){
    --d[j];E.push([i,j]);pick(j+1,r-1);E.pop();++d[j];
   }
  }
  pick(i+1,q);d[i]=q;
 }
 // Stabilizer of the degree profile makes any neighbor subset of the same class counts equivalent.
 const groups=[...new Set(D.slice(1))].map(x=>Array.from({length:n-1},(_,i)=>i+1).filter(i=>D[i]===x));
 function firstRow(g,r){
  if(g===groups.length){if(r===0)row(1);return;}
  for(let k=0;k<=Math.min(r,groups[g].length);k++){
   const S=groups[g].slice(0,k);
   for(const j of S){--d[j];E.push([0,j]);}
   firstRow(g+1,r-k);
   for(const j of S){++d[j];E.pop();}
  }
 }
 d[0]=0;firstRow(0,D[0]);return {D,examined,fail,found,first};
}
const cases=[
 [[6,3,3,3,3,3,3,3,3],3],[[5,4,3,3,3,3,3,3,3],3],[[4,4,4,3,3,3,3,3,3],3],
 [[7,3,3,3,3,3,3,3,3,3],5],[[6,4,3,3,3,3,3,3,3,3],5],[[5,5,3,3,3,3,3,3,3,3],5],
 [[5,4,4,3,3,3,3,3,3,3],5],[[4,4,4,4,3,3,3,3,3,3],5]];
for(const [D,lim] of cases)console.log(count(D,lim));
```
