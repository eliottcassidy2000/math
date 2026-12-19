# Pairwise-compatible Frobenius lifts need not admit a common choice

The [four-coordinate split order](erdos-split-frobenius-congruence-orders-choice-obstruction.md) already has incompatible pairs when all lifts are specified. The next obstruction is strictly stronger: **every pair can be chosen to commute while respecting every partition of the same order**, but no triple can be chosen together. Five coordinates are optimal in the split congruence-order class with three nondiscrete partitions.

Take coordinates a,b,c,d,e and the congruence partitions
```
P₂ = abc | de
P₃ = abd | ce
P₅ = ace | bd.
```
An allowed Frobenius lift at p selects one representative from each P_p block and must preserve *all* three partitions of the given order. In abcde order the entire menu is
```
2: b b b d d   or  c c c e e
3: a a c a c
5: a b a b a
```
These four functions satisfy the indicated preservation tests, and the list is exhaustive by testing the six choices of an ordered pair of representatives at each prime. All other primes have the identity.

The 3- and 5-lifts commute (both compositions are constant a). The first 2-lift commutes with 5 (both compositions are constant b), but with 3 its compositions differ (constants b and a). The second 2-lift commutes with 3 (both constants c), but with 5 its compositions differ (constants c and a). Thus one has genuinely compatible pairs on the **unchanged full order**, not just on orders with one constraint dropped. The discrepancy is a choice disagreement at the shared prime 2.

## Minimality certificate

Four coordinates have 13 partitions after removing discrete and universal partitions: there are 286 distinct unordered triples to test. Repetition cannot cause a new triple obstruction, since a repeated partition can use the same lift. A discrete partition has the identity lift. A universal partition can pick any common fixed point of the other two selected commuting lifts, which is available as the image of their composition. Thus it is enough to test the 286 triples; smaller coordinate sets can be enlarged by additional singleton coordinates in every partition without resolving an obstruction on the original set. The following exhaustive verifier finds no four-coordinate counterexample and the five-coordinate one above. This classification needs only the finite selector dictionary, not conjectural absolute-shtuka properties.

```javascript
function search(n,maxK){
const P=[];const X=Array(n);function gen(i,k){if(i===n){P.push(X.slice());return;}for(let b=0;b<=k;b++){X[i]=b;gen(i+1,Math.max(k,b+1));}}gen(0,0);
const ps=P.slice(1,-1),len=ps.length;
const preserves=(f,p)=>f.every((x,i)=>f.every((y,j)=>p[i]!==p[j]||p[x]===p[y]));
const S=ps.map(p=>{let bs=[];for(let j=0;j<n;j++)(bs[p[j]]??=[]).push(j);let f=[],ts=[];function r(i){if(i===bs.length){ts.push(p.map(a=>f[a]));return;}for(let x of bs[i]){f[i]=x;r(i+1);}}r(0);return ts;});
const V=S.map(ss=>ss.map(f=>ps.map(p=>preserves(f,p))));
const C=(f,g)=>f.every((x,i)=>f[g[i]]===g[x]);
let tried=0,found;
const rec=(U,start)=>{if(U.length===maxK){tried++;const D=U.map(p=>S[p].filter((f,i)=>U.every(q=>V[p][i][q])));if(D.some(d=>!d.length))return;
const project=(rows,depth)=>depth===rows.length||rows[depth].some(f=>!chosen.slice(0,depth).some(g=>!C(f,g))&&(chosen[depth]=f,project(rows,depth+1)));
let chosen=[];
for(let i=0;i<maxK;i++)if(!project(D.filter((_,j)=>i!==j),0))return;
if(!project(D,0)){found={n,U:U.map(i=>ps[i]),D,tried};return true;}return;
}
for(let j=start;j<len;j++)if(rec([...U,j],j+1))return true;
};rec([],0);return {n,maxK,tried,found};}
for(let n=4;n<=6;n++){let r=search(n,3);console.log(JSON.stringify(r));if(r.found)break;}
```
