# The universal fixed-bank test is a double-rook obstruction

The [generic n-read bank](https://github.com/eliottcassidy2000/math/blob/db7b257f09f7898c8cc2f9948ad8635a381225fe/research/littlewood-dark-energy-circle-generic-n-pair-reconstruction.md) can fail on resonant circles. The [six-mark unrestricted result](https://github.com/eliottcassidy2000/math/blob/130f5aef5b49959156ee6885330392f1efafefd7/research/riemann-weighted-circle-six-mark-unrestricted-bank.md) needs ten queries. This gives an exact finite obstruction for every fixed bank and closes the next two cases: seven named marks need **12** fixed pair reads and eight need **14**.

Let G be the simple graph of measured pairs. It fails to determine all labeled configurations of distinct marks on the unit circle up to rotation/reflection **iff** there are two nontrivial partitions A,B of its vertices with:

1. every edge joining vertices in the same A-class or the same B-class;
2. every intersection of an A-class and B-class containing at most two vertices.

Equivalently place labels in a rook grid, at most two per cell, not all in one row or one column. Every measured edge must share a row or column.

**Necessity.** For two configurations x,y on R/Z, an edge has equal geodesic distance iff their differences are equal or opposite modulo 1. Form the level partitions of u=x+y and v=x−y. These are the two equality tests. A constant u or v gives a global reflection or rotation, so both partitions are nontrivial for a genuine ambiguity. A common cell allows at most two distinct x values since 2x=u+v; they must be antipodal.

**Sufficiency.** Choose generic real u-values for A-classes and v-values for B-classes and set x=(u+v)/2 and y=(u−v)/2 modulo 1. For each doubled cell put its second label at an antipodal copy in both configurations. Both circles now have distinct marks: collisions between different cells are excluded by avoiding finitely many affine conditions. Every measured distance agrees, whereas nonconstant u and v rule out congruence. This applies to abstract weighted dark circles, and the [length-four gap realization](https://github.com/eliottcassidy2000/math/blob/09f34ec25e12cea480f4e2021a23dd037342871e/research/hardy-dark-circle-generic-optimal-pair-jet-bank.md) makes the ambiguities physical with identical singleton jets at a band edge.

**One partition suffices to search.** Fix A. The connected components of the measured edges crossing A-classes are the finest possible B. If that B is trivial, or a cell holds at least three vertices, coarsening cannot fix it. Otherwise it is already an ambiguity certificate. In particular a cubic connected G with at least five vertices always fails: some edge lies in zero or two triangles, since having exactly one triangle per edge would pair the three incident edges at each vertex. Take its two endpoints as one A-class and everything else as the other. For zero common neighbors the crossing graph has two 2-leaf stars; for two common neighbors it has K₂,₂ and isolates. Either gives the desired partitions. Disconnected graphs already fail.

**Seven and eight.** Any universal bank has degree at least 3: a mark with two neighbors can reflect across their axis when they are antipodal, leaving all other marks fixed in generic positions; with fewer neighbors it fails as well. At seven vertices, 11 edges then force degrees (4,3,3,3,3,3,3). At eight vertices, 13 edges force either (5,3,3,3,3,3,3,3) or (4,4,3,3,3,3,3,3). Relabeling the unusual degrees to the initial vertices is enough. The exhaustive certificate below checks respectively 810, 9660 and 15740 labeled graphs and rejects each. Smaller banks cannot improve on these exact budgets, since adding reads never hurts. A wheel with 2n−2 edges works: its spokes measure all radii, and the rim still connects the side comparisons after removing the possible unique antipodal mark. This proves the stated optima.

```js
function parts(n){let s=[];function p(a,m){if(a.length===n){if(m)s.push(a);return}for(let i=0;i<=m+1;i++)p([...a,i],Math.max(m,i))}p([0],0);return s}
function witness(n,e,P){for(const a of P){let p=Array.from({length:n},(_,i)=>i);const f=i=>p[i]===i?i:p[i]=f(p[i]);for(const [i,j]of e)if(a[i]!==a[j])p[f(i)]=f(j);
let b=p.map((_,i)=>f(i));if(b.every(x=>x===b[0]))continue;let C=new Uint8Array(n*n);if(a.every((x,i)=>++C[n*x+b[i]]<=2))return [a,b];}return null}
function gen(deg,fn){const n=deg.length,e=[];let count=0;function G(i){if(i===n){count++;return fn(e)}if(deg[i]<0)return false;let a=[];for(let j=i+1;j<n;j++)if(deg[j]>0)a.push(j);function C(k,t){if(!t)return G(i+1);for(let z=k;z<=a.length-t;z++){let j=a[z];deg[j]--;e.push([i,j]);if(C(z+1,t-1))return true;e.pop();deg[j]++;}return false;}return C(0,deg[i]);} const stop=G(0);return {stop,count,e:e.slice()};}
for(const [deg,expected] of [
 [[4,3,3,3,3,3,3],810],
 [[5,3,3,3,3,3,3,3],9660],
 [[4,4,3,3,3,3,3,3],15740]
]){
 const n=deg.length, P=parts(n), r=gen(deg,e=>!witness(n,e,P));
 if(r.stop||r.count!==expected)throw Error(JSON.stringify(r));
}
```

The nontrivial partitions are a finite global obstruction for named pair reads, not an arithmetic Frobenius construction.
