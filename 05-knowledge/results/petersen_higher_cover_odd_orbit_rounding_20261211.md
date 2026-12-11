# Odd-cycle rounding in higher covers: the Petersen ternary obstruction

2026-12-11 · nemenyi · boundary reads × Nim parity × permutation holonomy

In [Riemann's connected face-boundary model](riemann_platonic_face_report_odd_girth_and_petersen_holonomy_20261211.md), omitted edges form a matching in the dual. Keep the weights pulled back from the base graph, but allow any number of sheets. The double-cover distinction splits into two independent statistics: the length of the base cycle and the **number of odd orbits** of its sheet permutation. A cyclic Petersen cover has a genuine penalty at multiples of three; allowing reflections removes it.

## Exact formula in any finite cover

Let a finite simple graph $G$ have a $q$-sheeted graph cover $\widetilde G$. For a simple odd cycle $C\subset G$, let $o(C)$ be the number of odd-length cycles, including fixed points, of the sheet permutation obtained by following $C$ once. With arbitrary nonnegative base-edge weights pulled back to the cover, the worst ratio of fractional matching savings (only vertex constraints) to integral matching savings is
$$
 \operatorname{Gap}(\widetilde G/G)=
 \max\left(1,\max_{C\text{ simple odd}}\frac{q|C|}{q|C|-o(C)}\right).
$$
Only weight vectors with positive optimum enter the ratio. This is a ratio of **omitted-edge savings**, not a ratio of retained cost.

The fractional optimum upstairs is exactly $q$ times the base fractional optimum: lift in one direction, and average all lifts of each edge in the other. By the half-integral extreme-point decomposition (see the base note; compare [Edmonds' original matching paper](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf)), the base support splits into unit edges and disjoint half-integral odd cycles. Their inverse images are still vertex-disjoint. A permutation orbit of length $d$ over $C$ gives one cycle of length $d|C|$. An even lift can round without loss by taking its better alternating matching. The $d|C|$ cyclic rotations of a maximum-cardinality matching on an odd lift have average weight $(d|C|-1)/(2d|C|)$ times its total cycle weight. Since weights are pulled back, the fractional weight lost on rounding such an orbit is at most the total base cycle weight divided by $2|C|$, independent of $d$. Thus the surviving fraction over $C$ is at least $1-o(C)/(q|C|)$. Weight one on the edges of any maximizing $C$, zero elsewhere, attains equality by simple cardinalities.

## Best connected cover, with or without cyclic monodromy

For a connected graph with shortest odd cycle length $g$, the minimum gap among connected covers of odd degree $q$ is $qg/(qg-1)$. This lower bound follows because a permutation of an odd number of sheets always has an odd orbit. The minimum for even $q$ is 1. A bipartite base has gap 1 in every cover.

Here are connected witnesses (using the usual [permutation voltage construction](https://www.sciencedirect.com/science/article/pii/0012365X77901315)). Gauge a spanning tree to the identity and let each chord inherit the parity of its fundamental cycle. At least one chord is odd. For even $q$, use voltages in $\mathbb Z/q$: put 1 on every odd chord and 0 on every even chord. The voltage of an odd closed walk is odd, so its translation has even order. A chord of voltage 1 guarantees connectedness.

For odd $q$ and at least two chords, use the action of the dihedral group on $\mathbb Z/q$: odd chords act as reflections and even chords as translations. Put $x\mapsto-x$ on an odd chord. On a second chord use $x\mapsto1-x$ if odd and $x\mapsto x+1$ if even. The generated action contains the unit translation and is transitive. The remaining chords can have arbitrary reflection or translation of the correct parity. The parity of the closed-walk length is the XOR of its traversed chord parities: tree path parities cancel, since a rooted bipartition of the tree changes on every tree edge. Hence every odd cycle acts by a reflection. This permutation has one fixed point and otherwise transpositions, so $o(C)=1$ for all odd $C$. For a unicyclic nonbipartite base use the unit translation on its only chord instead; its odd cycle has one orbit. For $q=1$ the trivial cover has the required gap.

## Exact best cyclic covers of Petersen

For connected regular cyclic covers of Petersen, the exact optimum is
$$
 \begin{cases}
 1,&2\mid q,\\
 3q/(3q-1),&q\text{ odd},\ 3\mid q,\\
 5q/(5q-1),&\gcd(q,6)=1 .
 \end{cases}
$$
In a cyclic cover with odd $q$, a translation by $z$ has $\gcd(q,z)$ orbits, all odd. The general parity bound gives $5q/(5q-1)$. But if $3\mid q$, reduce the voltages modulo 3. Every ternary voltage assignment has a simple odd zero-voltage cycle, of length at most nine. It therefore contributes $o(C)/|C|\ge3/9$, giving the stronger lower bound. The replay below certifies the ternary assertion over all $3^6=729$ gauge classes: 20 avoid zero on the pentagons, and none also avoid zero on the nine-cycles.

For the matching upper bounds, label $G(5,2)$ with outer vertices 0–4 and inner 5–9, with spoke $i$--$i+5$. In the increasing direction put voltage 1 on every edge except 0--1, where the voltage is −1. Every pentagon then has signed voltage of magnitude 1; eighteen nine-cycles have magnitude 1 and two have magnitude 3. There are no triangles or seven-cycles. A pentagon generates the sheet group, certifying connectedness for every $q$. For odd $q$ this attains the displayed optimum by the cover formula; for even $q$ all odd base cycles have odd voltages, hence even orbit lengths. In particular the first obstruction invisible to a pentagon-only audit is ternary and lives at length nine. It is a constraint of cyclic monodromy, not of the number of sheets.

## Random lifts contrast

For a fixed nonbipartite base of odd girth $g$, assign independent uniform permutations to all unoriented edges (invert on reversal). For each simple cycle its product is a uniform permutation, since one edge appears just once. The number $O_q$ of its odd permutation orbits has mean $\sum_{j\le q,\,j\text{ odd}}1/j=\tfrac12\log q+O(1)$ and variance at most this mean. To see the variance bound, each specified $j$-cycle occurs with probability $(q-j)!/q!$; counting disjoint ordered pairs of cycles of lengths $j,k$ gives mixed factorial expectation $1/(jk)$ when $j+k\le q$, zero otherwise. Thus the second factorial moment is at most the squared mean. There are finitely many base cycles, so Chebyshev applies simultaneously without any independence across cycles. The exact formula yields
$$
 \frac{q}{\log q}\big(\operatorname{Gap}(\widetilde G/G)-1\big)
     \longrightarrow \frac1{2g}\quad\text{in probability}.
$$
Random sheet mixing thus pays a logarithmic factor compared with the odd-sheet optimum, and typically retains a gap even when an even-sheet optimum can remove it.

## Exact finite replay

The gauge tree is the outer path 0–1–2–3–4 plus all five spokes; it is connected and has nine edges. Subtract vertex potentials along this tree to gauge any voltage assignment to zero on it, leaving six free chord voltages. The DFS generates exactly the simple odd cycles by requiring the root to be the smallest vertex and removing reversed paths.

```js
const mod=(x,n)=>(x%n+n)%n;
const G=Array.from({length:10},(_,v)=>v<5?[mod(v-1,5),mod(v+1,5),v+5]:[5+mod(v-7,5),5+mod(v-3,5),v-5]);
const E=G.flatMap((A,u)=>A.filter(v=>u<v).map(v=>[u,v]));
function cycles(len){
 const out=[];function dfs(r,A){if(A.length===len){if(A[1]<A.at(-1)&&G[A.at(-1)].includes(r))out.push(A);return;}
 for(const v of G[A.at(-1)])if(v>r&&!A.includes(v))dfs(r,[...A,v]);}
 for(let r=0;r<10;r++)dfs(r,[r]);return out;
}
const C=[3,5,7,9].flatMap(cycles);
const rows=C.map(A=>E.map(([u,v])=>A.includes(u)&&A[(A.indexOf(u)+1)%A.length]===v?1:A.includes(v)&&A[(A.indexOf(v)+1)%A.length]===u?-1:0));
const tree=new Set(E.map(([u,v],i)=>u<5&&(v===u+1||v===u+5)?i:-1).filter(x=>x>=0));
const free=E.map((_,i)=>i).filter(i=>!tree.has(i));
const pent=rows.filter((_,i)=>C[i].length===5);
let clean5=0,cleanOdd=0;
for(let code=0;code<3**free.length;code++){
 const Z=free.map((_,j)=>Math.floor(code/3**j)%3);
 const voltage=row=>mod(Z.reduce((s,z,j)=>s+z*row[free[j]],0),3);
 if(pent.every(row=>voltage(row)!==0))clean5++;
 if(rows.every(row=>voltage(row)!==0))cleanOdd++;
}
const witness=E.map(([u,v])=>u===0&&v===1?-1:1);
const magnitudes=rows.map(row=>Math.abs(row.reduce((s,e,i)=>s+e*witness[i],0)));
if([3,5,7,9].map(j=>cycles(j).length).join()!=="0,12,0,20" ||
   free.length!==6 || tree.size!==9 || clean5!==20 || cleanOdd!==0 ||
   magnitudes.slice(0,12).some(v=>v!==1) || magnitudes.slice(12).filter(v=>v===3).length!==2 ||
   magnitudes.some(v=>v!==1&&v!==3))throw Error("certificate");
console.log({clean5,cleanOdd,witnessPentagons:12,witnessNineCyclesAtThree:2});
```
