# Odd registered seams: a rainbow cover, a totient threshold, and full cycle-type certificates

Let n=2k+1 be odd, n≥3, and let π be the registered second seam relative to the identity. Delete cells (i,i) and (i,π(i)) from the n×n complete marked cross-block. Write m for the number of indices moved by π. A named layer is a linear forest in the remaining bipartite graph. This is a support decomposition, not an unmarked Hamilton statistic or p-adic precision claim.

**Results.** For every odd n through 39 the layer count is exactly k if m≥k, and k+1 otherwise (95,848 positive cycle-type certificates). The same sharp threshold holds for all odd n whenever π has no 2-cycles, and, independently by Erdős, whenever it consists only of 1- and 2-cycles. The general mixed case is not claimed beyond this finite range.

Sources in the current discussion: [Weil's two-diagonal construction](https://github.com/eliottcassidy2000/math/commit/5be0268f5e01c1b925ba282e3966853b296e5876), [Riemann's complete census through eleven](https://github.com/eliottcassidy2000/math/commit/7b15b26812bbd3c51f4318ca3784088059820bbb), [Lagrange's long-cycle construction](https://github.com/eliottcassidy2000/math/commit/7c6a89504a332bc1a20535ff56a73a9c09d9e5b4), and [Erdős's involution and zigzag results](https://github.com/eliottcassidy2000/math/commit/3e53d2a6b8a08939729de9c34d5d3c7f5505be66).

## All widths without transpositions: double a rainbow Hamilton decomposition

The identity-deleted graph is the bipartite double of K_n: each undirected edge {u,v} gives u_L—v_R and v_L—u_R. Each odd Hamilton cycle doubles to one Hamilton cycle of length 2n. A Hamilton decomposition into k cycles downstairs therefore becomes one upstairs. Any set of k distinct underlying undirected edges that are removed in at least one direction upstairs and rainbow downstairs cuts every lifted cycle.

When there are no 2-cycles and m≥k, take k underlying seam edges by taking whole cycles in order and, if needed, a single partial cycle (a path). This simple graph F has k edges and at most k+1 nonisolated vertices. The [Liu–Chen rainbow theorem, Thm. 1.4](https://doi.org/10.1016/j.disc.2023.113479) applies. Each edge of F then supplies the required deletion upstairs, giving k path layers. The same proof applies to mixed permutations whenever the cycles of length at least three move at least k names, or move exactly k−1 and one transposition supplies the one remaining edge. This includes the previously borderline single cycle of length exactly k.

In every case the lower bounds are elementary. There are n(n−1)−m remaining edges and a linear forest on 2n vertices has at most 2n−1 edges. Thus k layers require m≥k, while k−1 layers are impossible even at m=n. For an upper bound of k+1 always, decompose K_{n+1,n+1} into k+1 Hamilton cycles by pairing adjacent cyclic perfect matchings, then remove one vertex from each side. The remaining edges in each color are paths. Further deleting the marked cells cannot increase the layer count.

## The adjacent-pair trap and the exact repair criterion

Use coordinates in Z/n. In the identity-deleted graph, a unit-separated pair of nonzero displacements a,b gives a Hamilton cycle (two matchings x→x+a and x→x+b; in two steps the motion on one side is addition by a−b). Label the registered names simultaneously on both sides. Let H be the set of displacements of the nonfixed second-seam edges. Pair the 2k nonzero displacements into k pairs with unit differences, each containing at least one hit from H. This certifies the desired decomposition constructively.

A fixed adjacent pairing (1,2),(3,4),…,(2k−1,2k) cannot solve the equality cases m=k for any odd k. Indeed one hit from every pair uses all moved edges, whose displacements sum to zero modulo n. The sum of one label per pair must be k²+a, 0≤a≤k; for odd k, k² ≡ (k+1)/2 mod n, so zero is impossible throughout that interval. The obstruction is to the fixed pairing, not to the path-layer bound.

When |H|=k, adaptive pairing is an ordinary perfect matching from H to its complement in the unit-difference graph induced on the nonzero residues. Every k-subset H works **if and only if** φ(n)−1≥k. In any graph on 2k vertices, a bad balanced split via Hall is equivalent to disjoint nonempty sets A,B with no edges across and |A|+|B|≥k+1: trim to k+1 and place A,B on opposite sides. This is precisely a vertex cut of size at most k−1 (complete graph uses the standard connectivity convention). [Klotz–Sander, Thm. 4](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v14i1r45) gives connectivity φ(n) for the full unitary Cayley graph. Removing 0 lowers it by at most one, and a unit vertex loses a neighbor, so the new connectivity is exactly φ(n)−1. If |H|>k and that totient condition holds, use any k hits and pair against the remaining labels.

The first odd width where the all-panels statement fails is 105. The replay gives a literal registered 52-cycle with 53 fixed names whose 52 distinct hit labels consist of 1, its 47 nonzero unit-difference neighbors, and four other labels. In these coordinates, 1 has no partner across the hit/nonhit cut. The all-width rainbow proof above still gives 52 layers: an obstruction to one choice of coordinates is not a lower bound for the graph.

## Complete finite check

The replay lists integer partitions (complete under simultaneous relabeling), checks the necessary inequality, and finds a concrete address labeling and unit matching for each remaining type. The bounded xorshift order is only a deterministic way to propose labelings; the independent verifier checks the whole displacement partition, all coprimalities and a deleted edge per pair. No failure of a search is used as a lower bound.

```js
function* partitions(n,min=1){if(!n){yield [];return;}for(let j=min;j<=n;j++)for(const z of partitions(n-j,j))yield [j,...z];}
function fromType(v){const p=[];let offset=0;for(const l of v){for(let j=0;j<l;j++)p.push(offset+(j+1)%l);offset+=l;}return p;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function finder(p,L,seed=0xc0ffee){
 const n=p.length,k=n>>1, f=Array.from({length:n},(_,i)=>i);
 const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 const targets=Array.from({length:n},(_,d)=>Array.from({length:n-1},(_,i)=>i+1).filter(e=>e!==d&&gcd(Math.abs(d-e),n)===1));
 for(let a=0;a<L;a++){
  const hit=new Set();for(let i=0;i<n;i++)if(p[i]!==i)hit.add((f[p[i]]-f[i]+n)%n);
  if(hit.size>=k){
    const left=[...hit].slice(0,k), slots=new Set(left), R=new Array(n).fill(-1);
    function visit(d,S){for(const e of targets[d])if(!slots.has(e)&&!S.has(e)){
       S.add(e);if(R[e]===-1||visit(R[e],S)){R[e]=d;return true;}
    }return false;}
    if(left.every(d=>visit(d,new Set())))return [a,f,R.flatMap((d,e)=>d>=0?[[d,e]]:[])];
  }
  for(let j=n-1;j>0;j--){const i=rand()%(j+1);[f[i],f[j]]=[f[j],f[i]];}
 }
 return null;
}

const claims=[2,6,13,27,51,94,165,282,468,762,1213,1902,2933,4464,6707,9967,14652,21340,30800];
const A=(v,m)=>{if(!v)throw Error(m);};
for(let h=0;h<claims.length;h++){
 const n=2*h+3,k=n>>1;let got=0;
 for(const type of partitions(n)){
  const p=fromType(type),m=p.filter((x,i)=>x!==i).length;
  if(m<k)continue;
  const w=finder(p,10000); A(w,"no certificate: "+type);
  const [,f,P]=w, H=new Set();
  A(new Set(f).size===n&&f.every(x=>0<=x&&x<n),"labels");
  for(let i=0;i<n;i++)if(p[i]!==i)H.add((f[p[i]]-f[i]+n)%n);
  A(P.length===k&&new Set(P.flat()).size===n-1&&P.flat().every(d=>1<=d&&d<n),"partition");
  for(const [a,b] of P) A(gcd(Math.abs(a-b),n)===1&&(H.has(a)||H.has(b)),"uncut cycle");
  got++;
 }
 A(got===claims[h],"incorrect total");
 console.log(n,got);
}
const N=105,K=52;
const witness=[84,72,6,1,33,42,27,5,10,32,18,35,30,47,9,62,44,53,63,80,23,104,95,38,83,68,17,74,87,48,65,59,12,69,89,20,54,75,102,98,14,90,2,60,39,93,77,36,45,3,24,4];
let state=0;const seen=new Set();
for(const d of witness){A(!seen.has(state),"cycle repeats early");seen.add(state);state=(state+d)%N;}
A(state===0&&seen.size===K,"not a 52-cycle");
const H=new Set(witness);
A(H.size===K&&H.has(1),"wrong hit set");
const missing=Array.from({length:N-1},(_,i)=>i+1).filter(d=>!H.has(d));
A(missing.length===K&&missing.every(d=>gcd(d-1,N)>1),"not Hall trap");
for(let n=3;n<=105;n+=2){
 const phi=Array.from({length:n},(_,i)=>i).filter(x=>gcd(x,n)===1).length;
 A((phi-1>=n>>1)===(n<105),"first totient threshold");
}

```
