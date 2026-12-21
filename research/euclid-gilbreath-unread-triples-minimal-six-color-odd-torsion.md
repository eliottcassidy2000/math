# Six colors are sharp for odd torsion in three-site unread inventories

Refine [Fermat's logarithmic addition compiler](https://github.com/eliottcassidy2000/math/blob/d4ad18ef46147254b9254fa19e2d4034f1596cad/research/fermat-gilbreath-three-site-unread-torsion.md). At width three the minimum number of colors for *any odd torsion* is **six**, even allowing nonsquarefree unread inventories. With six colors and squarefree inventories, there are exactly **30** labelled unread masks with odd torsion; all six-triple masks give cyclic group Z/3. Their geometry is fifteen perfect matchings on six colors, each with two orientations of a three-cycle.

## Construction and a cyclic family

For six colors take the unread triples
```
012, 013, 234, 235, 045, 145.
```
They identify the pairs (0,1), (2,3), (4,5). Orient the pairs cyclically; each pair is used intact, and each of the two colors of the next pair finishes a triple. The equations are 2a_i+a_(i+1)=t. After fixing one pair as reference zero, the other pair variables eliminate by unit pivots and the closing equation is 3t=0.

More generally the same directed cycle of k≥2 pairs has 2k colors, 2k triples, and one cyclic torsion factor of order **|1−(−2)^k|/3**. Start from a_0=0 and iterate a_(i+1)=t−2a_i around the cycle. Each step is a unit elimination, and the final equality is exactly (Σ_(j=0)^(k−1)(−2)^j)t=0. This gives orders 3,5,11,21,43 at lengths 3,4,5,6,7.

## Why five colors cannot suffice, even with repeated inventory entries

Write x_i for the first slope and y_i for the sum of the first two slopes of color i; the change of variables is integral and unimodular. A width-three inventory of type 3e_i has a private third slope, so eliminates by a unit. One of type 2e_i+e_j imposes y_i+x_j=t. The first such equation for a given i eliminates y_i; further ones from that same i merely identify their x_j variables. Hence arbitrary nonsquarefree unread masks reduce, for torsion purposes, to a partition of the first slopes into equal classes followed by the squarefree triple relations with these classes substituted.

For ≤5 colors the exact replay below considers every class-size partition and every rationally independent subset of such triple rows, with x_0 removed by the common-slope gauge. Across 704 independent sets the gcd of maximal minors is always 1 or 2. Any larger set has a rational basis subset, and adding rows in its rational span only quotients the finite torsion of that basis; it cannot create an odd prime. This proves the lower bound. The same private-variable argument at width two shows doubled inventories add no torsion whatsoever to the width-two squarefree graph formula.

There is also a short **noncomputational proof** of that lower bound. Pad the original named palette to exactly five colors with unused dummy colors, which only adds free variables. Complement each original squarefree unread triple to a pair of named colors. After the equalities from repeated inventories, write x_i for the class value of original color i (with multiplicity), and change the shared constant unimodularly to t'=Σ_(i=1)^5 x_i−t. The relations are now x_j+x_k=t' for the complementary pairs. If two endpoints were identified, the edge becomes a loop 2x_j=t'; parallel edges have no further effect. The resulting shared-constant multigraph presentation has torsion exactly (Z/2)^max(b−1,0), where b counts nonbipartite components including looped ones: a spanning tree alternates x and t'−x, and each odd chord or loop imposes the same relation 2x=t'. Thus the lower bound does not need the determinant census, and identifies the entire torsion group for any palette of at most five colors. In fact at ≤4 colors the quotient is always torsion-free: pad to five with a dummy color, which belongs to every nonempty complementary pair and is never identified, so the graph is bipartite. At five colors each nonbipartite component costs at least two original labels (two identified labels for a loop, or three labels for an odd simple cycle), hence the only possibilities are trivial torsion or Z/2. The latter is attained by squarefree triples 234 and 014 plus the four doubled inventories (2e_2+e_0),(2e_2+e_1),(2e_0+e_2),(2e_0+e_3). The doubles identify 0 with 1 and 2 with 3, leaving two disconnected loops.

## Six squarefree colors: exact classification

A rank-r minor has magnitude at most 2^r≤64 by the original row norms, so rational independence is detected modulo 101 and all possible odd divisors are checked through 61. The replay finds no independent subset with an odd rank loss before six rows. At six rows it finds exactly 30 with odd loss, all mod 3. The oriented matching constructions already give 30 distinct masks, so these are all of them. In the displayed mask a nonconstant mod-3 solution has pair values 0,2,1 in cyclic order and t=2 (or its nonzero scalar multiple). The only triples satisfying that solution are the six displayed triples. Any proper superset therefore removes the odd torsion. This gives the full squarefree six-color classification, not just a basis count.

### Exact verification

```js
const a=(()=>{
function parts(n){let ans=[];function f(x,b,L){if(!x){ans.push(L);return;}for(let k=b;k<=x;k++)f(x-k,k,L.concat(k));}f(n,1,[]);return ans;}
function subs(n,k,fn){function f(i,A){if(!k||A.length===k){fn(A);return;}for(;i+k-A.length<=n;i++)f(i+1,A.concat(i));}f(0,[]);}
function det(A){let n=A.length;if(!n)return 1;let z=0;for(let j=0;j<n;j++)if(A[0][j])z+=(j&1?-1:1)*A[0][j]*det(A.slice(1).map(x=>x.filter((_,i)=>i!==j)));return z;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a);}
let checked=0,all=new Set(),odd=[];
for(let n=1;n<=5;n++)for(let p of parts(n)){
 let c=p.flatMap((k,i)=>Array(k).fill(i)),m=p.length,D=new Map();
 subs(n,3,a=>{let v=Array(m).fill(0);v[m-1]=-1;for(let j of a)if(c[j])v[c[j]-1]++;D.set(v.join(),v);});
 let V=[...D.values()];
 for(let k=1;k<=Math.min(m,V.length);k++)subs(V.length,k,I=>{
  let g=0;subs(m,k,J=>{g=gcd(g,det(I.map(i=>J.map(j=>V[i][j]))));});
  if(g){checked++;all.add(g);let h=g;while(h%2===0)h/=2;if(h>1)odd.push([n,p,I,g]);}
 });
}
return {checked,all:[...all],odd};
})();
const b=(()=>{
const m=6,R=[];
for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++){let v=Array(m).fill(0);v[5]=-1;for(let x of [a,b,c])if(x)v[x-1]=1;R.push([v,[a,b,c]]);}
function add(B,v,p){v=v.map(x=>(x+p)%p);for(let j=0;j<m;j++)if(v[j]){if(B[j]){let a=v[j],b=B[j][j];for(let h=j;h<m;h++)v[h]=(b*v[h]-a*B[j][h]+p*p)%p;}else{let Q=B.slice();Q[j]=v;return Q;}}return null;}
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61],S={};
function f(i,A,B,C){for(;i<R.length;i++){let [v,w]=R[i],D=add(B,v,101);if(!D)continue;
 let E=C.map((x,j)=>x?add(x,v,P[j]):null);
 let Z=E.map((x,j)=>x?0:P[j]).filter(Boolean);for(let p of Z){let a=S[p]??(S[p]=[999,0,[]]);if(A.length+1<a[0]){a[0]=A.length+1;a[1]=0;a[2]=[];}if(A.length+1===a[0]){a[1]++;if(a[2].length<60)a[2].push(A.concat([w]));}}
 if(A.length<m-1)f(i+1,A.concat([w]),D,E);
}}
f(0,[],[],P.map(()=>[]));return S;
})();
if(a.checked!==704||a.odd.length||String(a.all)!=="1,2"||Object.keys(b).join()!=="3"||b[3][0]!==6||b[3][1]!==30)throw Error("census");
```

This is a finite inventory relation result. The unread masks are not asserted to arise on an actual consecutive-prime tape.
