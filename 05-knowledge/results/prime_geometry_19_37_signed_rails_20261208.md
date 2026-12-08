# Mixed versus binary rails on 19 and 37

Here (2,3,6) and (2,4,8) act as multipliers on the same hexagonal direction set. This is different from the simplex-rank use of (2,3,6), where the reciprocal exponents sum to one. It provides a separate, exact test of the mixed and binary mechanisms.

## 1. Equality of layers, not accidentally equal counts

Put H={u:u^3=1} and U=H∪−H in the multiplicative group of F_p. In these two primes H has order 3 and U order 6. The triangular-lattice quotient in each case uses the six steps U (the six roots of unity). The signed layer aH consists of the directed comparisons x→x+aH; the opposite comparisons have displacements −aH. Thus an equality of signed layers is stronger than equality of undirected contact sets. For p=19 the base H consists of squares and its converse consists of nonsquares, as in Paley 19. At p=37 both halves of U consist of squares; the H/−H mark is necessary and is not the quadratic character.

| p | mixed unsigned layers (2,3,6) | binary unsigned layers (2,4,8) | signed comparison |
|---|---|---|---|
| 19 | 2U,2U,4U | 2U,4U,U | 3H=2H, 6H=4H, 8H=−H |
| 37 | 2U,4U,8U | 2U,4U,8U | 3H=4H, 6H=8H |

The explanation is a consecutive-cube identity, not proximity: 3^3−2^3=19 and 4^3−3^3=37. Thus 3/2≡11 has order 3 mod 19, and 3/4≡10 has order 3 mod 37. If r is allowed to lift, both identities have exactly one prime-adic digit of agreement: for positive m,
    v_19((3/2)^(3m)−1)=1+v_19(m),
    v_37((3/4)^(3m)−1)=1+v_37(m).
This follows from the odd-prime lifting-the-exponent identity. It retains the distinction between equality of shadows and equality of transports.

Taking the product of the three multipliers adds another distinction. Mod 19 the binary product 64≡7 is in H; the mixed product 36≡−2 is in −2H. Mod 37 the products −1 and 27 are both in −H: they reverse every signed comparison in any translation-circulant tournament made by choosing one of each pair ±aH. Their difference as transports is a factor 26 in H. Thus 37 identifies the entire ordered three-layer contact profiles and the signed return, while retaining a hidden order-three difference in the actual address.

The six-step shortcut Collatz operators sharpen this. At 19 they are 11x and x. At 37 the six-even return is 11x and the six-odd return is 27(x+1)−1. Their linear parts are inverse and their composition in that order is translation x→x+26. It generates all 37 addresses, rather than reproducing the identity. The omitted binary register is still required to realize a parity word on actual integers.

## 2. An eight-color board one arc away from seven

Take the union of the three contact layers, ignoring multiplicity. At p=19 the mixed graph uses 2U∪4U and is isomorphic by scaling to the [previous 19-site six/seven address gate](collatz_19_tournament_six_seven_gate_20261208/README.md) before either edit. The binary graph uses all eighteen nonzero differences, so is K19.

At p=37 the common mixed/binary graph G on 37 sites has step set S=2U∪4U∪8U and degree 18. The six cosets are successive powers of 2 times U; multiplication by 8 interchanges S and its complement. Hence G is self-complementary, and its Fourier eigenvalues satisfy lambda_(8k)=−1−lambda_k on nonconstant characters. The graph has independence number 5. Its independence counts in sizes 0,…,5 are 1,37,333,888,629,111, and there are no larger sets. It follows that its chromatic number is at least eight. An eight-color partition is
    (0,1,10,19,28), (2,3,12,21,30), (4,5,16,17,29), (6,15,24,33,34),
    (7,20,31,32), (8,9,18,27,36), (11,22,23,35), (13,14,25,26).

Exactly two deletions are enough, and necessary, to get down to seven. With only one deletion, at most one color class can use both endpoints; its size can be at most six, and all other classes hold at most five. The capacity 6+6·5=36 is one short. Delete {1,9} and {2,31}; both are translates of the undirected step 8. A seven-color partition then is
    (0,1,9,10,19,28), (2,3,12,21,30,31), (4,15,20,25,36), (5,14,23,24,33),
    (6,11,22,27,32), (7,16,17,26,35), (8,13,18,29,34).
Five slots plus one spent edge per enlarged class gives the exact budget. Six colors are still impossible because even two deletions can increase total capacity from 30 to at most 32: remove one endpoint per spoiled pair to recover original independent classes.

Fix one deletion and use the other as the switch. The same [ordered guard reduction](collatz_19_tournament_six_seven_gate_20261208/PRIME-CLOCK-DIMENSION.md) gives a single arc distinguishing seven from eight transitive color classes. A seven-guard is C3[D6,D4,P7], with D6 the 26-site Paley-27 deletion, D4 the 13-site guard, and P7 the seven-site Paley guard. Their palette demands sum to 13 and a color cannot occur in all three blocks, so seven are necessary. Block palettes 123456,1237,457 suffice. Using the printed eight-coloring for the common site order, seven guards give 37+7·46=359 ordinary tournament vertices. Check the contact bit by the ordinary dichromatic number. No planar coloring conclusion follows.

## 3. Geometry price and the original number-theory analogies

The [prime-clock dimension theorem](collatz_19_tournament_six_seven_gate_20261208/PRIME-CLOCK-DIMENSION.md), based on [prime Fourier uncertainty](https://arxiv.org/abs/math/0308286), gives exact translation-equivariant dimensions: mixed vs binary = 12 vs 18 at 19; at 37 both cost 18. At 37 all the contact deletions in the switch can be made in R^18 by the independent edge-length perturbation theorem there. This is a symmetric starting dimension and a sufficient switching dimension, not an unrestricted minimum. There cannot be a planar version of this address board with these contacts: it retains every 2U edge. The 2U subgraph is isomorphic to the U triangular quotient. Pull any putative injective realization back to the lattice; adjacent triangles have four distinct addresses and force the two opposing equilateral positions. Propagation fixes the entire picture to a lattice isometry, contradicting the nonzero periods. Locally distinct is immediate here: use the map rho→11 on Z[rho], with kernel (4+3rho), of norm 37. Every nonzero kernel vector has Euclidean length at least sqrt(37)>2.

Two older analogies now have exact limits. For the simplex ledger, 18 and 36 are the orders of doubling in the two prime fields. Their reciprocal sum is 1/12, the same as the two high-rank counting exponents, but the disjoint sieve phases and geometric cosets are separate mechanisms. For twin-prime sandwiches, the binary centers 2,4,8 have flanks (1,3),(3,5),(7,9), and the divisibility-by-three obstruction persists for every power of two beyond 4. The modular identification 8H=−H at 19 is a different obstruction; it cannot be read as a primality test. Both use marked comparisons that must be preserved before collapsing the chart.

## Replay of the finite certificates (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
const mod=(x,p)=>((x%p)+p)%p;
function pow(x,k,p){let y=1;while(k--){y=y*x%p}return y}
for(const [p,a,b,e,o] of [[19,3,2,11,1],[37,3,4,11,27]]){
  let H=Array.from({length:p-1},(_,i)=>i+1).filter(x=>pow(x,3,p)===1);
  let aob=mod(a*pow(b,p-2,p),p);
  check(H.length===3&&H.includes(aob)&&aob!==1);
  check(mod(pow(2,p-2,p)**6,p)===e);
  check(pow(mod(3*pow(2,p-2,p),p),6,p)===o);
  check(new Set(Array.from({length:p-1},(_,j)=>pow(2,j,p))).size===p-1);
}
let p=37, U=Array.from({length:36},(_,i)=>i+1).filter(x=>pow(x,6,37)===1);
let S=new Set([2,4,8].flatMap(a=>U.map(u=>a*u%37)));
check([...S].every(z=>!S.has(8*z%37)));
let names=Array.from({length:37},(_,i)=>i), hist=Array(38).fill(0);
const edge=(a,b)=>S.has(mod(a-b,37));
function independent(rest,k){
  hist[k]++;
  rest.forEach((a,j)=>independent(rest.slice(j+1).filter(b=>!edge(a,b)),k+1));
}
independent(names,0);check(hist.slice(0,7).join()==="1,37,333,888,629,111,0"&&hist.slice(6).every(x=>x===0));
const c8=[[0,1,10,19,28],[2,3,12,21,30],[4,5,16,17,29],[6,15,24,33,34],[7,20,31,32],[8,9,18,27,36],[11,22,23,35],[13,14,25,26]];
const c7=[[0,1,9,10,19,28],[2,3,12,21,30,31],[4,15,20,25,36],[5,14,23,24,33],[6,11,22,27,32],[7,16,17,26,35],[8,13,18,29,34]];
function clashes(C){
  check(C.flat().slice().sort((a,b)=>a-b).join()===names.join());
  return C.flatMap(A=>A.flatMap((a,i)=>A.slice(i+1).filter(b=>edge(a,b)).map(b=>[a,b].join(":")))).join();
}
check(clashes(c8)===""&&clashes(c7)==="1:9,2:31");
```
