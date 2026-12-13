# Invisible edits in circuit probe banks are cycles and terminal paths

A direct-edge bank on the known seam optimum probes the change of each selected binary pair label. At each row assume its incident quotient directions are either a basis or a full circuit of length d+1. Call a basis row low. This includes the construction in [Cauchy's three-edit bank](https://github.com/eliottcassidy2000/math/commit/e01c0ab48c9544950fff960062bf3c16e465016a), but not every possible bank. On this class the minimum invisible *row support* is exactly
```
min(girth, 1 + shortest distance between two distinct low rows),
```
with an unavailable option interpreted as infinity. A known erased read can be handled by opening the corresponding edge at both ends; the same formula with new terminals applies unless an erased star can already hide one row.

## Local certificate

At row x an edit is a form λ_x on the d quotient bits. Its local signature at probe xy is λ_x(c(x)+c(y)). At a basis star every local bit vector is allowed. At a circuit star the local vectors are exactly the even-parity ones: the one relation on directions has every coefficient one, and the signature map is injective by spanning. The observed changed bit is the XOR of the two endpoint signatures.

If all probes are observed and the board change is invisible, both local endpoint bits on each edge agree. Their common-one edges form a subgraph of even degree at every circuit row, unrestricted degree at a low row. Conversely every such subgraph lifts **uniquely** to an invisible row assignment, because the two types of local signature maps are bijections onto those stated spaces. The support is exactly the set of nonisolated vertices of the subgraph. Every included simple cycle or path between two distinct low rows is itself valid. Every nonempty graph not containing a cycle is a forest, with at least two leaves in any nontrivial component, which here must be low. This proves the distance formula and also describes the whole kernel, not just its minimum. In each connected component the binary dimension is |E|−|V|+1 when there is no low row, or |E|−|V|+#low otherwise: the high-row incidence equations have their only dependence when they include all rows of the component.

## Known erasures

An erased edge gives one free stub at each endpoint, with no equality condition between them. At a low row with a stub, selecting just that stub already hides one edit. At a circuit row two stubs suffice, by selecting both. If either case occurs the exact invisible support minimum is one. Otherwise low rows have no stubs and all circuit rows have at most one. In the visible probe graph take as terminals the original low rows and the circuit rows with a stub. A stub's bit is forced by the visible degree parity at its row; there is no nonempty assignment with only stubs in this case. Thus the cycle/terminal-path formula applies to the visible graph and these terminals without change.

In particular an all-circuit bank tolerates any **single known erasure** with its invisible-support distance unchanged: a new path between the two endpoints of the erased edge closes to a cycle of the same vertex count in the original graph. Cycles not using that edge survive, and cycles using it become such paths. In contrast any two erasures at one row of an all-circuit bank can hide a one-row edit. These are statements about known missing reads, not unknown adversarial bit flips.

## What changes over odd fields or residue rings

[Hardy's residue-ring construction](https://github.com/eliottcassidy2000/math/commit/8632eab5e25f87257f379616293ddcd7b37f38c7b) motivates retaining the actual unit-circuit coefficients. Assume each star again has an invertible basis or a unit circuit: its local scalar signatures satisfy one relation whose coefficients a_(v,e) are all units, and every signature in that hyperplane comes from a unique row form. Orient an edge u→v and use local directions pointing away from their endpoints. For an invisible assignment its local values have the form t_e at u and −t_e at v. The high-row equations are a signed incidence matrix weighted by the a_(v,e).

Over a field, let J be a connected candidate edge support with n_J vertices, m_J edges, and l_J terminals. If l_J>0 its weighted incidence kernel has dimension m_J−n_J+l_J. A row dependence would propagate through nonzero edge coefficients, starting at zero from a terminal (which has no row), so no nontrivial dependence remains. If l_J=0 the kernel dimension is m_J−n_J+1 when the gains a_(u,e)/a_(v,e) multiply to 1 around every cycle (invert the gain on a reverse traversal), and m_J−n_J otherwise. Indeed any row dependence chooses one nonzero scalar at a root and propagates ratios; the product around each cycle is exactly its consistency condition. The minimum invisible row support is the least n_J among connected J with positive stated dimension. A flow with smaller actual support is already included on its own support, so one does not have to force nonzero values on every edge of J. Thus an individual odd-field cycle is visible unless its gain product balances; an unbalanced connected subgraph can still hide if it has more edges than vertices. The unweighted girth formula is special to the binary unit circuit.

Over Z/mZ take the minimum of the field answers over primes p|m, with directions and local unit relations reduced mod p. A field collision lifts with coordinates multiplied by m/p. Conversely a nonzero ring collision has some nonzero p-primary component; divide that component by its common p-adic valuation before reducing mod p to get a field collision on at most the same row support. The known-erasure rules are unchanged, since one free stub with a unit coefficient solves its local equation and two free stubs can alone hide one row. This is a support theorem for full scalar reads, not for a zero/nonzero observation.

## Replay

The eight-color K₄,₄ bank uses the four differences in a coset of a two-dimensional subspace, an actual three-bit circuit at each row. Also test the bank after removing one edge permanently (turning its endpoints into basis rows). Compare the formula against direct enumeration of actual quotient forms under all zero-, one- and two-erasure choices. The final histograms count scenarios by minimum invisible support.

```js

const q=8,base=[];
for(let x=0;x<4;x++)for(let y=4;y<8;y++)base.push([x,y]);
const dot=(a,b)=>{let p=0;for(let x=a&b;x;x&=x-1)p^=1;return p;};
function predict(bank,erased){
 let deg=Array(q).fill(0),st=Array(q).fill(0);
 for(const [x,y] of bank){deg[x]++;deg[y]++;}
 for(const [x,y] of erased){st[x]++;st[y]++;}
 if(st.some((n,v)=>n+(deg[v]===3)>1))return 1;
 const edges=bank.filter(([a,b])=>!erased.some(([x,y])=>x===a&&y===b));
 function dist(a,b,skip=-1){
  let queue=[a],D=Array(q).fill(Infinity);D[a]=0;
  for(let i=0;i<queue.length;i++){
   let x=queue[i];
   for(let n=0;n<edges.length;n++)if(n!==skip){
    let [u,v]=edges[n],y=x===u?v:x===v?u:-1;
    if(y>=0&&D[y]===Infinity){queue.push(y);D[y]=D[x]+1;}
   }
  }
  return D[b];
 }
 const L=Array.from({length:q},(_,v)=>v).filter(v=>deg[v]===3||st[v]>0);
 let out=Infinity;
 for(let i=0;i<edges.length;i++)out=Math.min(out,1+dist(...edges[i],i));
 for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)out=Math.min(out,1+dist(L[i],L[j]));
 return out;
}
function first(bank,erased){
 const edges=bank.filter(([a,b])=>!erased.some(([x,y])=>x===a&&y===b));
 const f=Array(q).fill(0);
 function test(i,k){
  if(k===0)return edges.every(([x,y])=>!dot(f[x]^f[y],x^y));
  if(q-i<k)return false;
  if(test(i+1,k))return true;
  for(let a=1;a<8;a++){f[i]=a;if(test(i+1,k-1))return true;}
  f[i]=0;return false;
 }
 for(let k=1;k<=4;k++){f.fill(0);if(test(0,k))return k;}
 return Infinity;
}
const B=[base,base.slice(1)];
const observed=[];
for(const bank of B) {
 const tests=[[]];
 for(let i=0;i<bank.length;i++){
  tests.push([bank[i]]);
  for(let j=i+1;j<bank.length;j++)tests.push([bank[i],bank[j]]);
 }
 const hist={};
 for(const E of tests){
  const a=predict(bank,E),b=first(bank,E);
  if(a!==b)throw Error(JSON.stringify({E,a,b}));
  hist[a]=(hist[a]??0)+1;
 }
 observed.push(hist);
}
console.log(observed);

if(JSON.stringify(observed)!==JSON.stringify([{1:48,2:72,4:17},{1:93,2:27,4:1}]))throw Error("histogram");
```
