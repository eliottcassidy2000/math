# Source and sink winners give a two-sided endpoint-rank surcharge

The [one-sided triangular minor bound](https://github.com/eliottcassidy2000/math/blob/feaf3a4592d12ed44967097538009fc7bd07596c/research/gilbreath-prime2-sharp-endpoint-budget-at-fixed-binary-rank.md) can count **both** incoming and outgoing winners at once. This complements [the adjacent-swap surcharge](https://github.com/eliottcassidy2000/math/blob/519107b68135de25f66c3de04ebf189bd270b9ae/research/weil-gilbreath-endpoint-budget-adjacent-swap-defect.md): it gives no extra term on symmetric supports, but on asymmetric supports the per-contact surcharge does **not** divide by the total matching size.

For a marked matching label rows and columns alike. In its diagonal-nonzero submatrix write O_i and I_i for the closed outgoing and incoming supports of label i, and a_i,b_i,c_i for |O_i|, |I_i|, |O_i∪I_i|. Over every field the rank of the full matrix is at least
```
Σ_i [1/a_i + 1/b_i − 1/c_i].
```
Relative to the outgoing-only bound V, the gain is exactly Σ_i |O_i excluding I_i|/(b_i c_i) in this certificate. If all incoming and outgoing sizes are at most D and there are L one-way contacts, then
```
r − V >= L / (D(2D−1)).
```
The bound for D=2 is sharp: a directed 3-cycle with diagonal ones has rank 2 over F₂ and yields exactly 2 in the two-sided test, versus 3/2 from outgoing winners. The 3-by-3 row support (111,110,001) gives equality in the two-sided rank bound over every field, and disjoint copies preserve equality. This is a coordinate mask theorem, not yet a claim on allowed prime endpoints.

## Why the union is triangular

Choose one random ordering of the named labels. Take every label that is earliest in its own outgoing support **or** earliest in its own incoming support. Let A be the outgoing winners, and B the incoming winners not already in A.

* Arcs within A go forward in the order, since their sources are outgoing winners.
* Arcs within B go backward, since their targets are incoming winners.
* There is no arc from A to B: the source in A would have to come before the target, while the target in B would require the reverse.

Thus order B in reverse, then A in forward order. Every selected support entry off the diagonal now lies strictly above the diagonal, giving a nonsingular marked triangular minor. The probability of choosing i is the sum of the incoming and outgoing win probabilities minus their overlap, exactly 1/a_i+1/b_i−1/c_i. Crucially, both wins are measured in the *same order*; independent priority lists would not rule out cross arcs.

This is the source/sink version of the earlier [rooted tournament decomposition](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/04-computation/tournament_root_split_source_sink_certified.cpp): a change of order glues the two perspectives without paying for the overlap twice. Since the adjacent-swap test also detects nontrivial reciprocal neighborhoods, take the larger of the two independent rank bounds (or apply them on separate blocks, if justified), not their sum.

## Exhaustive replay

```js
function pop(x){let k=0;while(x){x&=x-1;k++}return k}
function rank(A){
 const P=[];for(let y of A)while(y){const j=31-Math.clz32(y);if(P[j])y^=P[j];else{P[j]=y;break}}
 return P.filter(Boolean).length;
}
function score(A){
 const n=A.length,B=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i]>>j&1)B[j]|=1<<i;
 let V=0,W=0,L=0,D=1;
 for(let i=0;i<n;i++){const a=pop(A[i]),b=pop(B[i]),c=pop(A[i]|B[i]);V+=1/a;W+=1/a+1/b-1/c;L+=pop(A[i]&~B[i]);D=Math.max(D,a,b);}
 return {V,W,L,D,B};
}
let nchecked=0,orderChecks=0;
for(let n=1;n<=4;n++)for(let w=0;w<2**(n*(n-1));w++){
 let A=Array.from({length:n},(_,i)=>1<<i),s=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)A[i]|=(w>>s++&1)<<j;
 const r=rank(A),g=score(A);if(r+1e-9<g.W||g.W+1e-9<g.V+g.L/(g.D*(2*g.D-1)))throw Error("bound");
 function visit(order,used){
  if(order.length<n){for(let i=0;i<n;i++)if(!(used>>i&1))visit([...order,i],used|(1<<i));return}
  let S=0,O=[],I=[];
  for(let i of order){if(!(A[i]&S))O.push(i);else if(!(g.B[i]&S))I.push(i);S|=1<<i}
  const list=[...I.reverse(),...O];for(let i=0;i<list.length;i++)for(let j=0;j<i;j++)if(A[list[i]]>>list[j]&1)throw Error("triangular");
  orderChecks++;
 }
 visit([],0);nchecked++;
}
const A=[7,3,4];if(Math.abs(score(A).W-2)>1e-9)throw Error("sharp");
console.log({nchecked,orderChecks});
if(nchecked!==4165||orderChecks!==98697)throw Error("census");
```

## Combine both methods on one marked minor

One can improve on taking the larger bound, by measuring adjacent-swap activity of the **two-sided** rule rather than the original one-sided rule. Let W be its expected count. For each pair i,j, conditional on adjacency, let η' be the chance that the orientation changes the count. Then
```
r >= W + sum_(i<j) η'_(i,j)/(2m).
```
The proof is the same disjoint-pair orientation argument, now applied to this new minor: each pair orientation can change only the total of its own two contributions, because the earlier index sets of all other positions are unchanged. Optimizing disjoint adjacent pairs simultaneously, then averaging the two pair partitions, gives the bound. This is not an addition of previously computed surcharges.

Each η' is an explicit four-set calculation. Remove {i,j} from the two in/out supports at each vertex. The four unblocked indicators are 1 when the paired slot precedes all members of the respective sets. The orientation loss of putting i second is that i was previously a winner but both its ways of winning are now blocked by j or by earlier outsiders; analogously for j. The swap changes the total exactly when the two losses differ. Expand that Boolean function of four indicators by subset Möbius inversion. The expected product for any index subset is 1/(1+size of the union of those supports), because the pair is contracted into one uniform ordering item. The replay finds 3,468 supports through size four where this bound strictly improves both predecessors as real-valued inequalities (their ceilings need not differ).

```js
// Run after the preceding replay, or with its definitions of pop, rank and score.
function eta2(A,B,i,j){
 const n=A.length,C=(1<<i)|(1<<j),a=A[i]&~C,b=B[i]&~C,c=A[j]&~C,d=B[j]&~C;
 // Each indicator is a Boolean function of four "unblocked" tests.
 const lose=(test,x,y,inOther,outOther)=>(test>>x&1||test>>y&1)&&!((test>>x&1&&!outOther)||(test>>y&1&&!inOther));
 let F=Array.from({length:16},(_,x)=>Number(!!lose(x,0,1,B[i]>>j&1,A[i]>>j&1)!==!!lose(x,2,3,B[j]>>i&1,A[j]>>i&1)));
 for(let k=1;k<16;k*=2)for(let x=0;x<16;x++)if(x&k)F[x]-=F[x^k];
 let v=0;for(let x=0;x<16;x++){const U=(x&1?a:0)|(x&2?b:0)|(x&4?c:0)|(x&8?d:0);v+=F[x]/(pop(U)+1);}
 return v;
}
let tight=[],strict=0,checked=0;
for(let n=1;n<=4;n++)for(let z=0;z<2**(n*(n-1));z++){
 let A=Array.from({length:n},(_,i)=>1<<i),t=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)A[i]|=(z>>t++&1)<<j;
 const g=score(A),r=rank(A);
 let sum=0,old=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   sum+=eta2(A,g.B,i,j);
   const a=A[i],b=A[j],x=a>>j&1,y=b>>i&1;
   if(x)old+=1/(pop(a)-1);if(y)old+=1/(pop(b)-1);if(x&&y)old-=2/(pop(a|b)-1);
 }
 let bound=g.W+sum/(2*n);if(bound>r+1e-8||sum<-1e-8)throw Error([n,z]);
 if(bound>Math.max(g.W,g.V+old/(2*n))+1e-9){strict++;if(tight.length<4)tight.push({A,r,V:g.V,W:g.W,old:g.V+old/(2*n),bound});}
 checked++;
}
console.log({checked,strict,tight});
if(checked!==4165||strict!==3468)throw Error("combined replay");
```
