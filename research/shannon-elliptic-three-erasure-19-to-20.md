# Nine-CM trace banks for three erased lanes: 19 ≤ n ≤ 20

Extend [the sharp one-erasure and two-erasure theorems](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md) and [Euler's three-erasure cut-bank bracket](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md). An unrestricted bank identifying every rational elliptic isogeny class after erasure of any three entire Frobenius lanes must have at least 19 lanes; 20 suffice. This remains an infinite exact trace identifiability statement, not a finite rank algorithm.

## Lower bound: the 18-column boundary is a triangle decomposition

For a proposed n-lane bank with all nine CM characters independent, use its rank-nine binary row code and a parity-check matrix H of rank m=n−9. Three-erasure robustness requires the full minimum distance at least four (every named CM support has weight s≥4) and the projection outside any CM support, modulo that row, to have distance at least four. The support is a circuit and its span has dimension s−1. After quotienting by that span, the outside check columns must be nonzero, distinct and sum-free: a three-column dependence would erase a hidden distinction. A sum-free set in F2^t has size at most 2^(t−1), because it is disjoint from its translate by any one of its own elements. Thus with t=m−s+1,

```
n−s = 8+t ≤ 2^(t−1).
```

For n≤17, m≤8 and s≥4, so t≤5. The inequality fails for t≤4. Equality is not needed: only t=5 is possible, forcing n=17 and all rows of weight four. These must be pairwise disjoint, since any other row must have four ones outside the first. Nine disjoint four-sets are impossible.

For n=18, only weights four or five are possible. Every weight-four row is disjoint from all others. Let a rows have weight four, b=9−a weight five. Removing the 4a disjoint columns leaves at most N=18−4a columns and 5b incidences. Pairwise intersections of the b weight-five rows are at most one. Hence the sum of binomial(column weight,2) is at most C(b,2); convexity gives an integer lower bound by distributing 5b incidences as evenly as possible over N columns. For a=1,2,3,4 these lower bounds are 38,45,60,144, respectively, while the upper bounds are 28,21,15,10. Larger a already requires >18 columns. Therefore a=0.

With nine weight-five rows on 18 columns, there are 45 incidences. The convex lower bound on their pair intersection sum is 36, equal to C(9,2). Equality forces every row pair to meet exactly once and nine columns each of weights two and three. Each named row must occur in three triples and two pairs: it has degree five and meets eight other rows once. Consequently the pair columns form a 2-regular simple graph on nine named vertices. The triple columns partition its complement into triangles. Up to relabeling the possible pair graphs have cycle-size partitions 9, 6+3, 5+4, 3+3+3. Exhaust all triangle decompositions (exact recursion on an uncovered edge). There are 2,6,0,12 respectively; none satisfies the robust kernel inequalities. The 9-cycle cases have projected distance two, and the other nonempty cases already have rank deficiency. Thus n=18 is excluded exactly.

## Upper bound: four extra columns repair the affine plane

Take the 16 columns of the nine-row AG(2,4) code and add four particular masks. The full twenty masks in binary coordinate notation are

```
401, 33, 65, 1, 18, 162, 322, 2, 20, 36, 196, 260, 24, 296, 72, 136, 112, 128, 256, 15
```

The four additional columns are 112,128,256,15. Every column is distinct and nonzero. Testing all 511 nonzero linear combinations and each of the nine CM projections gives minimum four. By the established trace-bank criterion, any three erased columns leave every required stabilizer span and the global span intact.

## Exact replay

```js
function solve(){const N=9,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};let edge=new Map,edges=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){edge.set(i*N+j,edges.length);edges.push([i,j])}const bit=(i,j)=>1n<<BigInt(edge.get(Math.min(i,j)*N+Math.max(i,j)));let out=[];for(let parts of [[9],[6,3],[5,4],[3,3,3]]){let pair=[],blocked=0n,t=0;for(let p of parts){for(let i=0;i<p;i++){let a=t+i,b=t+(i+1)%p;blocked|=bit(a,b);pair.push((1<<a)|(1<<b));}t+=p;}let full=((1n<<BigInt(edges.length))-1n)^blocked,tr=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){let m=bit(i,j)|bit(i,k)|bit(j,k);if(!(m&blocked))tr.push([m,(1<<i)|(1<<j)|(1<<k)])}let lists=edges.map((_,i)=>tr.filter(x=>x[0]&(1n<<BigInt(i))));let covers=0,good=0,witness=null,mins={};function check(S){let m=18;for(let x=1;x<512;x++){let w=S.filter(v=>pc(x&v)%2).length;if(w<m)m=w;for(let i=0;i<9;i++)if(x!==1<<i){let w=S.filter(v=>!(v&(1<<i))&&pc(x&v)%2).length;if(w<m)m=w;}}return m}function rec(r,T){if(!r){covers++;let S=pair.concat(T);let m=check(S);mins[m]=(mins[m]??0)+1;if(m>=4){good++;if(!witness)witness=S}return}let best=null;for(let i=0;i<edges.length;i++)if(r&(1n<<BigInt(i))){let a=lists[i].filter(x=>(x[0]&r)===x[0]);if(!a.length)return;if(best===null||a.length<best.length)best=a;if(best.length===1)break}for(let [m,s]of best)rec(r^m,T.concat(s));}rec(full,[]);out.push({parts,covers,good,witness,mins});}return out}
const out=solve();
const expected=[{"parts":[9],"covers":2,"good":0,"witness":null,"mins":{"2":2}},{"parts":[6,3],"covers":6,"good":0,"witness":null,"mins":{"0":6}},{"parts":[5,4],"covers":0,"good":0,"witness":null,"mins":{}},{"parts":[3,3,3],"covers":12,"good":0,"witness":null,"mins":{"0":12}}];
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("triangle decomposition");
const A=[401,33,65,1,18,162,322,2,20,36,196,260,24,296,72,136,112,128,256,15],pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
if(A.includes(0)||new Set(A).size!==20)throw Error("columns");
let min=20;
for(let x=1;x<512;x++){min=Math.min(min,A.filter(v=>pc(x&v)%2).length);
 for(let i=0;i<9;i++)if(x!==1<<i)min=Math.min(min,A.filter(v=>!(v&(1<<i))&&pc(x&v)%2).length);
}
if(min!==4)throw Error("upper");
console.log(out,min);
```

The search of triangle decompositions only needs one representative per graph isomorphism type because permuting the nine named CM coordinates preserves the robust property. It retains the actual masks, not only the weights. The 19-lane case remains open in this note.
