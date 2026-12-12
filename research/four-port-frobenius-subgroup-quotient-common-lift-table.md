# Common Frobenius frames on the four-port tensor: the complete quotient table

The [four-port tensor torus](https://github.com/eliottcassidy2000/math/commit/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b) \(X=\Delta_{3,4}\) has two independent winding values, represented by flat edge weights modulo port gauges. The [reflection obstruction](https://github.com/eliottcassidy2000/math/commit/cfaa282c7421f8cbc2fbd988e8f7b20674182626) and [translation square-class test](https://github.com/eliottcassidy2000/math/commit/a40a8fa5dbb684b069cb655e64756ba75e8655ab) sit inside one quotient mechanism. The table below gives the integral projection data for **all subgroups of the shared port permutations**.

## Reduction for an arbitrary bank of twists

Over \(K=\overline{\mathbb F}_p\), generate \(\Gamma\subset\mathbb Z\times S_4\) by the twist pairs \((a_i,P_i)\), where \(a_i\ge1\) is the Frobenius degree and \(P_i\) acts by port relabeling. Use pullback on weights; equivalently choose the opposite permutation convention throughout. Put \(d=\gcd a_i\), \(q=p^d\),
\[
H=\{h:(0,h)\in\Gamma\},\quad (d,R)\in\Gamma,\quad Y=X/H.
\]
Then \(R\) normalizes \(H\). Write \(A=H_1(X,\mathbb Z)_H\) for the coinvariants, \(B=H_1(Y,\mathbb Z)\), and \(j:A\to B\) for the projection. Common fixed classes are the characters of \(A/(qR-I)A\). Exactly the characters in the image of
\[
\operatorname{Hom}(B/(qR-I)B,K^\times)
   \ \xrightarrow{\ j^*\ }\ \operatorname{Hom}(A/(qR-I)A,K^\times)
\]
admit one common fixed edge representative.

In fact \(H\) fixes a representative precisely when the edge weights descend to the quotient cell structure, since the group preserves roles and does not reverse a cell's orientation. The remaining condition is the one twist \((d,R)\) on that quotient. Its fixed classes there lift to fixed edge weights: the group of vertex gauges is a torus (the graph is connected), and the Frobenius discrepancy is removable by the surjective isogeny with exponent matrix \(qR-I\) on that gauge torus. This still works when \(B\) has torsion. All data in the displayed test are integral finite presentations; the \(R\) action is just relabeling on the cell orbits. No cross-characteristic transfer is implicit.

## Exact integral projection

Use port labels \(0,1,2,3\). The source basis is the difference between paths \(B_0\to C_1\to A_0\) and \(B_0\to C_2\to A_0\), then the analogous difference using \(C_3\). These form a basis by the one-seam repair of the original torus. Up to conjugating \(H\) and choosing output bases, the following are the target groups and images of these two cycles. In the cyclic order-four row the first coordinate shown is free and the second is modulo two.

| Pure port subgroup \(H\) | \(H_1(Y,\mathbb Z)\) | Images of the two source cycles |
|---|---|---|
| Identity | \(\mathbb Z^2\) | \((0,1),(-1,0)\) |
| \(\langle(23)\rangle\) | \(\mathbb Z\) | \(1,1\) |
| \(\langle(123)\rangle\) | \(0\) | \(0,0\) |
| \(\langle(01)(23)\rangle\) | \(\mathbb Z^2\) | \((-1,1),(1,1)\) |
| \(\langle(0123)\rangle\) | \(\mathbb Z\oplus\mathbb Z/2\) | \((2,1),(0,0)\) |
| \(S_3\) fixing 0 | \(0\) | \(0,0\) |
| \(\langle(01),(23)\rangle\) | \(\mathbb Z\) | \(1,1\) |
| \(S_4\) | \(0\) | \(0,0\) |
| Order-eight group preserving \(\{\{0,1\},\{2,3\}\}\) | \(\mathbb Z\) | \(2,2\) |
| \(A_4\) | \(0\) | \(0,0\) |
| The translation Klein four | \(\mathbb Z^2\) | \((0,2),(-2,0)\) |

The certificate enumerates all 30 subgroups by adjoining permutations, and uses all conjugates of each of the 11 representatives. For each quotient, take the vertex, oriented edge and face orbits. Choose a spanning tree in its quotient graph; cycle coordinates are the non-tree edge coefficients. Reduce the triangle relations and the two projected cycles by integer unit elimination. In every row the residual relation list is zero, except for a single \(2e\) relation in the cyclic order-four row. Thus the mixed free/torsion projection is not an inference from numerical Betti numbers.

## Why the order-four case is not just a square restriction

Force ordinary coefficient Frobenius together with the pure port subgroup \(\langle(0123)\rangle\), for instance by using degree-one-in-\(q\) twists with ports identity and \((0123)\). The common winding classes are then \(C_{q-1}\), since the order-four permutation has the reflection action on the winding lattice. The reflection fixes the first winding coordinate and forces the second to be trivial in the displayed basis. A character of the quotient evaluates on the first winding as \(u^2\epsilon\), where \(u\in\mathbb F_q^\times\) and \(\epsilon\in\mathbb F_q^\times[2]\). For odd \(q\equiv1\bmod4\) this is only the square subgroup. For odd \(q\equiv3\bmod4\) the torsion sign is a nonsquare and repairs the whole obstruction. For even \(q\) squaring is already onto. In contrast, the order-eight row has no torsion sign and loses half the common winding classes for **every** odd \(q\). Thus the obstruction is not encoded by the induced reflection alone, or even by the free quotient rank.

The table classifies this marked torus model and provides an exact test before attempting descent. It does not prove that a global shtuka must use a common representative rather than transition gauges.

## Exact integral certificate

```javascript
const A=[0,1,2,3],id=A;
function perms(x){return x.length?x.flatMap((a,i)=>perms(x.filter((_,j)=>i!==j)).map(q=>[a,...q])):[[]];}
const P=perms(A), key=p=>p.join(""), mul=(p,q)=>q.map(j=>p[j]),inv=p=>A.map(i=>p.indexOf(i));
function grp(xs){
 const M=new Map([[key(id),id]]), Q=[id];
 for(const a of Q)for(const b of xs){const g=mul(a,b),k=key(g);if(!M.has(k)){M.set(k,g);Q.push(g);}}
 return Q.sort((a,b)=>key(a).localeCompare(key(b)));
}
const gkey=G=>G.map(key).sort().join("|");
const groups=new Map([[key(id),[id]]]), stack=[[id]];
for(const G of stack)for(const p of P)if(!G.some(q=>key(p)===key(q))){
 const H=grp([...G,p]),k=gkey(H);if(!groups.has(k)){groups.set(k,H);stack.push(H);}
}
const orbits=new Set();
function model(H){
 const v=(r,i)=>r*4+i, act=(x,p)=>v(x>>2,p[x%4]);
 const VO=x=>Math.min(...H.map(p=>act(x,p)));
 const eo=(x,y)=>H.map(p=>[act(x,p),act(y,p)]).sort((a,b)=>a[0]-b[0]||a[1]-b[1])[0].join(",");
 const E=[...new Set(A.flatMap(i=>A.filter(j=>j!==i).flatMap(j=>[eo(v(0,i),v(1,j)),eo(v(1,i),v(2,j)),eo(v(2,i),v(0,j))])))];
 const T=Array.from({length:12},(_,i)=>i),find=x=>T[x]===x?x:T[x]=find(T[x]);
 const N=[];
 for(const e of E){const [u,w]=e.split(",").map(Number),x=find(VO(u)),y=find(VO(w));if(x===y)N.push(e);else T[x]=y;}
 const F=A.flatMap(i=>A.filter(j=>j!==i).flatMap(j=>A.filter(k=>k!==i&&k!==j).map(k=>[eo(v(0,i),v(1,j)),eo(v(1,j),v(2,k)),eo(v(2,k),v(0,i))])));
 const row=f=>N.map(e=>f.filter(x=>x===e).length);
 let M=F.map(row);
 function d(i,j){const f=x=>[eo(v(1,0),v(2,x)),eo(v(2,x),v(0,0))];return row(f(i)).map((z,k)=>z-row(f(j))[k]);}
 let test=[d(1,2),d(1,3)];
 for(let k=0;k<N.length;k++){
  const a=M.findIndex(r=>Math.abs(r[k])===1);if(a<0)continue;
  const [p]=M.splice(a,1);
  for(const r of [...M,...test]){const c=r[k]*p[k];for(let j=0;j<N.length;j++)r[j]-=c*p[j];}
  M=M.map(r=>r.filter((_,j)=>j!==k));test=test.map(r=>r.filter((_,j)=>j!==k));N.splice(k,1);k--;
 }
 const R=[...new Set(M.filter(r=>r.some(Boolean)).map(JSON.stringify))];
 return {dim:N.length,R,im:test};
}
const expect={
 "0123":[2,[],[[0,1],[-1,0]]],
 "0123|0132":[1,[],[[1],[1]]],
 "0123|0231|0312":[0,[],[[],[]]],
 "0123|1032":[2,[],[[-1,1],[1,1]]],
 "0123|1230|2301|3012":[2,["[2,0]"],[[1,2],[-2,0]]],
 "0123|0132|0213|0231|0312|0321":[0,[],[[],[]]],
 "0123|0132|1023|1032":[1,[],[[1],[1]]],
 "0123|0132|0213|0231|0312|0321|1023|1032|1203|1230|1302|1320|2013|2031|2103|2130|2301|2310|3012|3021|3102|3120|3201|3210":[0,[],[[],[]]],
 "0123|0132|1023|1032|2301|2310|3201|3210":[1,[],[[2],[2]]],
 "0123|0231|0312|1032|1203|1320|2013|2130|2301|3021|3102|3210":[0,[],[[],[]]],
 "0123|1032|2301|3210":[2,[],[[0,2],[-2,0]]]
};
for(const [k,H] of groups){
 if(orbits.has(k))continue;
 for(const p of P)orbits.add(gkey(H.map(q=>mul(mul(p,q),inv(p)))));
 const z=model(H);
 if(JSON.stringify([z.dim,z.R,z.im])!==JSON.stringify(expect[k]))throw Error(k);
 console.log({H:k,size:H.length,...z});
}
if(groups.size!==30||orbits.size!==30||Object.keys(expect).length!==11)throw Error("subgroups");
console.log({count:groups.size});
```
