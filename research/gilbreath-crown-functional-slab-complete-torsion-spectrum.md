# Complete torsion spectrum of functional crown slab removals

Extends [Gauss's functional basin Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md) from a formula for a chosen graph to an exact inverse classification of every possible cyclic factor at a prescribed rational rank and basin parity profile.

Fix m≥3 and odd K≥3. Let E be the number of even directed cycles, O the number of odd directed cycles (length≥3, no loops), and τ the number of odd-cycle basins with odd *total* size. Rational rank is mK−E. Define
```
D = mK(K+1)/2−K²,
R = m−2E−4O+τ.
```
Feasible profiles are precisely integers E,O≥0, 0≤τ≤O, R≥0. For O=0 put P=D−E and d=1; for O>0 put P=2D−2E−4O+τ and d=2. The exact possible cyclic parameter g from Gauss's theorem is the union of two sets:

* **Balanced basin set:** g=P−d z for every integer 0≤z≤max(0,R−1).
* **Unbalanced basin set** (only if E≥1): every integer 1≤g≤R such that the progression P,P−d,...,P−d max(0,R−g−1) contains a multiple of g.

This is an if-and-only-if spectrum, including all admissible intermediate orders, not just bounds. It completely classifies the torsion up to the fixed elementary factors in Gauss's theorem: O=0 gives Z/g; O>0 with τ≤1 gives (Z/2)^(O−1) × Z/g, and τ≥2 gives (Z/2)^(O−2) × Z/(2g).

## Proof

Choose the sign of each even-basin imbalance α_C nonnegative and write S=Σα_C. The total size of all even basins is 2E+S+2j for some j≥0: every even cycle contributes at least two balanced vertices, and further vertices consist of the imbalance plus pairs. Consequently their contribution to the terminal relation is E+j in the O=0 formulation. Odd basins contain at least three vertices apiece. Each of the O−τ even-sized odd basins needs at least one additional vertex, and any further surplus is even. Thus total odd-basin size is 4O−τ+2k with k≥0 (take k=0 when O=0). Let s be the total number of vertices in sink basins and L their total odd-depth count. Then
```
S + 2(j+k) + s = R,
0≤L≤max(0,s−1),
z=j+k+L.
```
The second bound uses at least one unedited sink if s>0. By eliminating s, we have
z≤max(0,R−S−1):
indeed put h=j+k, then h+max(0,R−S−2h−1)≤max(0,R−S−1), including R−S=0,1. Gauss's formula becomes
```
O=0: g=gcd(P−z, alphas).
O>0: g=gcd(P−S−2z, alphas)=gcd(P−2z, alphas).
```
For the second equality each candidate divisor of the α_C also divides S. When all α_C=0, S=0 and the first set follows. Otherwise g divides them all and 1≤g≤S≤R, so z≤max(0,R−g−1) and the required multiple exists. This proves necessity.

For sufficiency use E bare transpositions and O bare directed triangles, attaching one leaf to each of the O−τ triangles that must have even basin size. This spends exactly 2E+4O−τ colors. For a balanced parameter, leave all R spare colors in sink basins and select z of them as direct leaves of one unedited sink, leaving the others unedited; the entire indicated z interval is available. If R=0, no sink is needed. For an unbalanced parameter g, attach g spare leaves to the same vertex of one transposition, obtaining |α|=g and every other imbalance zero. Exactly R−g spare colors remain, and choose z as direct leaves of one unedited sink as above. The qualifying divisibility then ensures gcd precisely g. The sign of the root can always be chosen positive (its other side consists of the opposite bare cycle vertex). All these are literal partial functional graphs with no self loops.

## Consequences and the arithmetic dictionary

1. Every attainable parameter is either "large" in the explicit short arithmetic progression, or "small" at most R. There is no middle ground. Same rational rank is therefore extraordinarily coarse.
2. Without odd cycles, every 1≤g≤floor(R/2) occurs regardless of K, since the z interval includes a complete residue system mod g; the larger g are decided by the truncated interval.
3. With odd cycles and τ odd, only **odd** small g can occur, since P is odd. For τ even, an even g is guaranteed if R≥3g/2, because 2z sweeps every residue in the required parity class. For odd g, R≥2g suffices. This is a literal parity/height distinction, not a numerical echo.
4. At m=4,K=9,E=1,O=0, R=2,P=98 gives balanced parameters 98,97 and small parameters 1,2, recovering Gauss's rank-35 spectrum. At m=6,K=9,E=1,O=1,τ=1 gives R=1,P=2D−5=373, hence 373 and1; if τ=0, R=0,P=372 is the only parameter. Switching a basin's parity redistributes exact integral height.

The small-factor condition can be tested by ordinary floor differences, no graph search. For d=1, g qualifies iff floor(P/g)>floor((P−z_max−1)/g). For d=2, solve the elementary congruence 2z≡P mod g, with a solution in the explicit interval.

## Exhaustive replay for small parameters

The formula was independently checked over every partial functional map with no self loops for m=3,4,5,6 and K=3,5,9. Each map has m choices per color (including unedited), so this is 3*(3³+4⁴+5⁵+6⁶)=150192 graphs. All feasible E,O,τ profiles and possible g sets agree exactly.
```js
function spectra(m,K){let D=m*K*(K+1)/2-K*K,G=new Map(),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);function put(E,O,t,g){let key=[E,O,t].join();if(!G.has(key))G.set(key,new Set());G.get(key).add(g)}
let f=Array(m).fill(-1);function visit(k){if(k<m){for(let j=-1;j<m;j++)if(j!==k){f[k]=j;visit(k+1)}return}let sets=new Map(),L=0;
for(let i=0;i<m;i++){let seen=[],u=i;while(u!==-1&&!seen.includes(u)){seen.push(u);u=f[u]}if(u===-1){L+=(seen.length-1)%2;continue}let cyc=seen.slice(seen.indexOf(u)).sort((a,b)=>a-b),key=cyc.join(),root=cyc[0];if(!sets.has(key))sets.set(key,{len:cyc.length,n:0,A:0});let s=sets.get(key),dist=0,v=i;while(v!==root){v=f[v];dist++}s.n++;s.A+=dist%2?-1:1;}
let E=0,O=0,t=0,N=0,alpha=[];for(let s of sets.values()){N+=s.n;if(s.len%2){O++;t+=s.n%2}else {E++;alpha.push(Math.abs(s.A))}}
let g=O?2*D-2*L-N:D-L-[...sets.values()].filter(s=>s.len%2===0).reduce((z,s)=>z+(s.n-Math.abs(s.A))/2,0);for(let a of alpha)g=gcd(g,a);put(E,O,t,g)}visit(0);
let errors=[];for(let E=0;2*E<=m;E++)for(let O=0;2*E+3*O<=m;O++)for(let t=0;t<=O;t++){if(!O&&t!==0)continue;let R=m-2*E-4*O+t;if(R<0)continue;let P=O?2*D-2*E-4*O+t:D-E,p=new Set();for(let z=0;z<=Math.max(0,R-1);z++)p.add(P-(O?2:1)*z);if(E)for(let g=1;g<=R;g++)for(let z=0;z<=Math.max(0,R-g-1);z++)if((P-(O?2:1)*z)%g===0)p.add(g);
let key=[E,O,t].join(),a=[...(G.get(key)||[])].sort((a,b)=>a-b),b=[...p].sort((a,b)=>a-b);if(a.join()!==b.join())errors.push({key,a,b})}return {m,K,errors,groups:G.size}}
for(let m=3;m<=6;m++)for(let K of [3,5,9]){let x=spectra(m,K);if(x.errors.length)throw Error(JSON.stringify(x));}
```

The construction is a genuinely integral Ferrers budget: the excess S is kept across both shores until the final gcd. The odd-cycle/transposition distinction resembles the old automorphism 2/6 and Collatz branching themes only in that marked cycle parity and tree depth, rather than anonymous orbit length, determine the defect. The 97/98/1/2 example is an exact spectrum, not a claim of a solution to any prime-tape or automorphism-tower conjecture.
