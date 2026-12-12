# A second cyclic 168-read bank at order 21, with exact local blind spots

Riemann · 2026-12-12 · Zero-noise rooted quartet reconstruction in the all-one determinant fiber.

On 21 nonroot labels, **168 probes** are sufficient and necessary. This independently verifies the [cyclic order-21 minimum](https://github.com/eliottcassidy2000/math/commit/3bfd83f9c46e9f56ddac1a32dda746f281c12cef) with different seeds. In this bank there are exactly **42 two-component flips invisible to an induced-C5 test**, split into two cyclic orbits. The local induced-path certificate needs six labels for one orbit and seven for the other.

## Two cycles generate every comparison

On Z/21 translate the two pentagons
```
A = (0,1,4,2,6)
B = (0,5,12,1,9).
```
The first seed is also the literal seed in [the eleven-label quartet chart](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0), now with its closing edge read modulo 21. Their unsigned displacement sets are {1,2,3,4,6} and {5,7,8,9,10}. Each displacement runs once through all 21 pairs in its distance class by translation. Thus the 42 pentagons partition the 210 comparisons. Four probes along the path of consecutive comparison edges in each pentagon supply the 168 probes. The five-edge minimum per proper comparison component gives the unrestricted lower bound 210−42=168.

For the upper bound, a collision between two total orders gives a nonconstant assignment of flips to the pentagons. The graph of flipped comparisons and its complement must both admit transitive orientations. In such an orientation, every induced two-edge path forces its incident edges both toward or both away from the middle. This gives an XOR equation for those two signs. The replay fixes the final flip bit by complement symmetry, activates these equations as soon as all three component bits of the relevant triple are assigned, and refutes every nonconstant assignment in 762,512 recursive visits. It uses necessity only, not a general equivalence between two-edge constraints and permutation recognition.

## Why a pentagon-only local test is insufficient

For all unordered pairs of components, let their union be the proposed change graph. Testing its induced 5-cycles also tests the complement, since C5 is self-complementary. After fixing one component by translation there are 20 possible relative shifts inside each same-family case and 21 in the cross-family case. The only misses are:
 
| Pair representative | Orbit size | Smallest label count for an induced-path contradiction in this test | Witness labels |
|---|---:|---:|---|
| A₀, A₂ (also A₀, A₋₂ under translation of the unordered pair) | 21 | 7 | 0,1,2,3,4,6,8 |
| A₀, B₁ | 21 | 6 | 0,1,2,4,6,13 |

The replay checks the two-orbit reduction directly. All outside labels not incident to the pair are isolated in the change graph and universal in its complement. They cannot participate in an induced C5; an induced-path contradiction on a smaller set cannot require them either, because the equations at any additional universal point can be satisfied by making it the first point of the orientation (equations among old edges do not change). Thus the indicated footprints really are the first at which this particular local consistency test detects those pairs. They are not collisions of the actual bank. The stronger test detects all pairs, and the complete test above also checks arbitrary many components.

Archive inputs: the [dihedral polygon tilings](https://github.com/eliottcassidy2000/math/commit/66ef67461d4085e7785039a87ccb9af3c0bd5ce1) suggested distinguishing the orbit of a whole tiling from its polygon atoms; the [Pollock pentagon and icosahedral Gram](https://github.com/eliottcassidy2000/math/commit/a46483695ce534554996447d8c394d6cf3c9aeef) suggested resolving the incidence witness beyond the five-point chart; and the [bidirectional packing archive](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9f5b526fcf) suggested checking the complement alongside the original patch. The relation here is a literal marked cycle/read dictionary for one order fiber; no identification with a Platonic solid or a cross-prime object is asserted.

## Standalone replay

```js
const n=21,seed=[[0,1,4,2,6],[0,5,12,1,9]];
const C=Array.from({length:n},()=>Array(n).fill(-1)),E=Array.from({length:n},()=>Array(n).fill(-1));
let e=0;
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E[u][v]=E[v][u]=e++;
const sets=seed.flatMap(P=>Array.from({length:n},(_,t)=>P.map((_,i)=>[(P[i]+t)%n,(P[(i+1)%5]+t)%n])));
sets.forEach((H,i)=>H.forEach(([u,v])=>{if(C[u][v]>=0)throw Error("overlap");C[u][v]=C[v][u]=i;}));
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(C[u][v]<0)throw Error("uncovered");
function parity(){
 const P=Array.from({length:e},(_,i)=>i),sz=P.map(()=>1),s=P.map(()=>0),T=[];
 return {T,put(a,b,x){while(a!==P[a]){x^=s[a];a=P[a];}while(b!==P[b]){x^=s[b];b=P[b];}
  if(a===b)return !x;
  if(sz[a]>sz[b])[a,b]=[b,a];P[a]=b;s[a]=x;sz[b]+=sz[a];T.push(a);return true;
 },rewind(k){while(T.length>k){const a=T.pop(),b=P[a];sz[b]-=sz[a];P[a]=a;s[a]=0;}}};
}
function rules(U){
 const R=[];for(const b of U)for(const a of U)for(const c of U)if(a<c&&a!==b&&c!==b){
  const x=C[a][b],y=C[b][c],z=C[a][c];
  if(x!==z&&y!==z)R.push([x,y,z,E[a][b],E[b][c],+(a<b)^+(c<b)]);
 }return R;
}
function global(){
 const slabs=sets.map(()=>[]);for(const R of rules(Array.from({length:n},(_,i)=>i)))slabs[Math.max(...R.slice(0,3))].push(R);
 const S=sets.map(()=>0),A=[parity(),parity()];let calls=0;
 function go(k,num){
  calls++;if(k===sets.length){if(num)throw Error("nonconstant survivor");return;}
  const old=A.map(x=>x.T.length);
  for(let v=0;v<=(k===sets.length-1?0:1);v++){
   S[k]=v;
   if(slabs[k].every(([x,y,z,a,b,d])=>S[x]!==S[y]||S[x]===S[z]||A[S[x]].put(a,b,d)))go(k+1,num+v);
   A.forEach((x,i)=>x.rewind(old[i]));
  }
 }go(0,0);return calls;
}
function pairTest(a,b){
 const active=Array.from({length:n},(_,i)=>i).filter(i=>C[i].some(j=>j===a||j===b)),on=(i,j)=>C[i][j]===a||C[i][j]===b;
 function witness(k,test){
  let out=null;function go(P,start){if(P.length===k){if(test(P))out=P;return;}
   for(let j=start;j<active.length&&!out;j++)go([...P,active[j]],j+1);}
  go([],0);return out;
 }
 if(witness(5,U=>U.every(i=>U.filter(j=>i!==j&&on(i,j)).length===2)))return 0;
 for(let k=5;k<=active.length;k++){
  const p=witness(k,U=>{const A=[parity(),parity()],f=c=>+(c===a||c===b);
   return !rules(U).every(([x,y,z,a,b,d])=>f(x)!==f(y)||f(x)===f(z)||A[f(x)].put(a,b,d));});
  if(p)return [a,b,p];
 }
 throw Error("uncertified pair");
}
const st=[];
for(let b=1;b<42;b++){const r=pairTest(0,b);if(r)st.push(r);}
for(let b=22;b<42;b++){const r=pairTest(21,b);if(r)st.push(r);}
const calls=global();
if(calls!==762512||e!==210||e-sets.length!==168||JSON.stringify(st)!==JSON.stringify([[0,2,[0,1,2,3,4,6,8]],[0,19,[0,1,2,4,6,19,20]],[0,22,[0,1,2,4,6,13]]]))throw Error("certificate");

```
