# Exactly three edge marks repair the five-port ternary ring, and six ports need five

Here a mark names one **unoriented binary port-pair direction** inside the projective space of the ternary comparison ring. The goal is to recover the entire set of genuine port-pair directions, not assign names to the ports. More precisely a mark set succeeds if every ring automorphism fixing each of its marked projective lines preserves the genuine port-pair direction set. This is the relative version of [the unmarked geometry obstruction](hardy_ternary_line_ring_recovers_tetrahedron_then_loses_ports_20261211.md).

**Results.** At five ports the minimum is three marks. The minimum families are exactly a two-edge path on three ports and an edge on the other two. There are 30 on labeled ports. At six ports the minimum is five marks, exactly the spanning trees (1,296 on labeled ports). For the ternary line chart at every m≥6 divisible by 3, the same tree criterion holds and the minimum is m−1. At m>6 this does not refer to the optimal lower read depth.

Use the intrinsic space V of zero-sum full coordinate words, with its dot product over F₃, as in the unmarked proof. All of its isometries lift to ring automorphisms and the automorphism kernel on V does not affect this problem. Distinct actual edge lines are orthogonal exactly when their edges are disjoint.

## Five ports

If a port is untouched by the marks, assign it −1 and all other ports +1 in g. This is a zero-sum vector of norm 2. The isometry v↦v−(v·g)g fixes each marked vector, because g is constant on the endpoints of each marked edge. The isometry sends any root between the exceptional port and another port to a weight-five vector. Hence every port must be touched. Two edges cannot do it. Three edges touching all five form the two components of sizes three and two in the statement.

Conversely mark a path on a triple and the edge on the remaining pair. For an isometry fixing those three projective directions, each mark vector is scaled by ±1. The two path vectors have nonzero dot product, so their signs agree. Compose with a global sign and, if necessary, interchange the two remaining ports to make all three signs positive. The resulting isometry fixes pointwise the hyperplane U spanned by the three marks. Its orthogonal complement in V is spanned by r, the all-ones vector on the triple and zero on the pair. Since r∈U and r is isotropic, a vector v outside U satisfies v·r≠0. For any isometry A fixing U pointwise, Av−v=cr, and equality of norms gives 2c(v·r)=0, so Av=v. Then A is the identity. Undoing the global sign and port swap preserves all true edge lines. Counting the triple and two-edge path gives 10×3=30 families.

## Multiples of three

Here r=(1,…,1) spans the radical of V. If the marked edges fail to span V, choose a nonzero linear form ℓ annihilating their span and change its sign if needed to ensure 1+ℓ(r)≠0. Then A(v)=v+ℓ(v)r is an invertible isometry fixing every marked vector. Some root has ℓ≠0 because roots span V. That root goes to a word of weight m−1: after adding a nonzero constant to all coordinates, precisely one of its two former nonzero positions is zero. This is not an edge for m≥6. Thus spanning is necessary.

A spanning tree spans V by the leaf argument for incidence vectors. The graph on its edges joining two adjacent edges is connected. Those pairs have nonzero dot product, forcing the signs of the images of all marked vectors to agree. An isometry fixing these projective directions is therefore ±1, which preserves all true edges. Fewer than m−1 edges cannot span; with exactly m−1 a spanning set is a tree. This is the role of the radical: at six ports a disconnected mark set allows a shear even when the five-port argument by a reflecting direction no longer applies.

## Exact replay

Enumerate 5,120 labeled mark choices through the claimed minimum. Explicit reflecting or shearing witnesses are checked for every failing choice; the proof above accounts for the succeeding cases.

```js
const F=x=>((x%3)+3)%3, dot=(a,b)=>F(a.reduce((s,t,i)=>s+t*b[i],0));
const supp=a=>a.filter(Boolean).length;
for(const m of [5,6]){
 const E=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const a=Array(m).fill(0);a[i]=1;a[j]=2;E.push({i,j,a});
 }
 let checked=0, good=0;
 const best=m===5?3:5;
 for(let mask=0;mask<2**E.length;mask++){
  const S=E.filter((_,i)=>mask>>i&1);
  if(S.length>best)continue;
  checked++;
  const parent=Array.from({length:m},(_,i)=>i);
  const root=i=>i===parent[i]?i:root(parent[i]);
  for(const {i,j} of S)parent[root(i)]=root(j);
  const isolated=parent.findIndex((_,i)=>S.every(e=>e.i!==i&&e.j!==i));
  if(m===5 && isolated>=0){
   const g=Array(m).fill(1);g[isolated]=2;
   const A=a=>a.map((v,i)=>F(v-dot(a,g)*g[i]));
   if(S.some(e=>dot(e.a,g))||!E.some(e=>supp(A(e.a))===5))throw Error("reflection");
  }else if(m===6 && new Set(parent.map((_,i)=>root(i))).size>1){
   const b=parent.map((_,i)=>+(root(i)===root(0)));
   if(dot(b,Array(m).fill(1))===2)for(let i=0;i<m;i++)b[i]=F(-b[i]);
   const A=a=>a.map(v=>F(v+dot(a,b)));
   if(dot(b,Array(m).fill(1))===2||S.some(e=>dot(e.a,b))||
      !E.some(e=>supp(A(e.a))===5))throw Error("shear");
  }else good++;
 }
 if (good!==(m===5?30:1296))throw Error("marked examples");
 console.log({m,checked,good});
}
```
