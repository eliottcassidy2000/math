# Four reads detect a thick Pascal clock

The [cap-ten wheel witness](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) has a two-height attractor of time period 28. [Cantor's mode calculation](https://github.com/eliottcassidy2000/math/commit/77b3cc6aa362f2955f9dec1e6e0c5a850894edbb) gives the primary factors, and [Fibonacci's stable projector](https://github.com/eliottcassidy2000/math/commit/09f57be43c4ecf3c0d7b3d1cd81f74db2bff3b3b) counts the full clocks and reconstructs the stable tape from a time column. Here the readout is different: certify only the **dyadic period factor**, from a few named cells of one initial row, even if it still contains its transient component.

The polynomial method is classical; see [Martin, Odlyzko and Wolfram](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf). The one-sided rule here is D=I+S with S a unit shift, as on a staggered two-height Gilbreath tape. Do not replace it by unshifted symmetric Rule 90 on the same even ring; that can change the dyadic thickness.

## The four-cell theorem

Take a binary tape u on a ring of length N=P m, with P a power of 2 and m>1 odd. Let j<P also be a power of two. Let T be the eventual time period under D. Then the 2-part of T is at most j **iff** all the following parities vanish, indices taken mod N:
```
u_i + u_(i+P) + u_(i+mj) + u_(i+P+mj).
```
No phase normalization or burn-in is required. If the 2-part is larger, exactly four known cells suffice to certify it, and no certificate revealing at most three individual cells can do so. A fixed parity bank is optimal at (P−j)(m−1) reads, each of weight four. The worst-case unknown-tape raw query cost is still N: certifying the all-zero input requires reading every position, since any one flip gives a nonzero rectangle.

**Spectral equivalence.** View S as multiplication by x in the binary cyclic ring. The nilpotent primary f=x+1 of D has thickness at most P; I+S^P=(1+S)^P kills it. At any other spatial primary, let e be the thickness supported by u in that primary. The odd-order unit 1+x on the residue field has some odd order h. The polynomial (1+x)^h−1 has simple zeros there, since its derivative is nonzero at all such roots. Thus the corresponding time period has 2-part equal to the least power of two ≥e. On the same primary, S^(m j)−I=(S^m−I)^j annihilates exactly the supported thicknesses e≤j, because x^m−1 has simple roots in characteristic two. I+S^P is invertible on that primary and kills the transient primary; multiplying the two tests gives the four entries above. No assumption that the *odd* part of T divides m is used.

**Geometric equivalence.** Write i in CRT coordinates (a,b)∈Z/P × Z/m. The change by P moves only b, one generator at a time, and the change by m j moves only a, one generator among a's in a fixed residue mod j. For each such residue, this is a (P/j)×m rectangle grid. Summing elementary rectangles gives the mixed parity on any rectangle. All these parities vanish exactly when that grid is an additive table A(a)+B(b). Across the j grids such tables have dimension j(P/j+m−1)=P+j(m−1). Choose a corner and the row/column through it in each grid; every other cell gives one independent four-corner check. This proves the fixed-bank size. In each CRT grid interpret a known cell as a labelled edge between its row and its column. Any selection of ≤3 cells forms forests, so its labels extend to an additive table by choosing vertex potentials. That proves the four-read lower bound for a known violating tape.

**Erased cells and weights.** A partial tape can rule out an additive completion iff the graph of available cells has a cycle with odd label XOR. Its minimum certificate uses the shortest such cycle, or the minimum-weight one for nonnegative read costs. A forest gives no obstruction, and every cycle must sum to zero for additive tables; conversely, if all cycles sum to zero, propagate vertex potentials through a spanning forest. The weighted test is implementable by a two-sheet graph with coordinate (vertex,parity): an edge of label b changes parity by b, and the shortest path between the two lifts of a common vertex projects to an odd closed walk. Strip repeated vertices to obtain an odd simple cycle of no greater weight. For a literal six-read example, expose only the six cells of an alternating 6-cycle in a 3×3 subboard, with exactly one marked 1. No rectangle is available, yet the six cells certify the higher mode and every proper subset is consistent. This contrasts with active row-degree costs or an unmarked length count; only the lifted cycle parity matters.

## The actual wheel word needs four named sites, not a 28-step watch

For the 28-cell numerical witness, the height-3 positions at depth two, using index zero, are 0,2,22,26. With P=4,m=7,j=2, the four sites 0,4,14,18 have bits 1,0,0,0 and certify a 2-part of four immediately. Every nontrivial seventh-root spatial mode has odd time order seven: 1+x belongs to F₈ and is neither 0 nor 1 there. Hence the full eventual period is 28. This is a readout of a known two-height ring, not a test for whether a prime wheel supplies that ring, whether a finite prime strip persists, or whether a mixed integer row has already entered two heights.

## Atlas provenance

[Shifted dyadic thickness](shifted-rule90-dyadic-thickness-exact-parity-law.md) warns that the temporal rule and spatial marking must stay typed. The [middle-out zero frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-middle-out-periodic-zero-frontier.md) uses a different Pascal observation with an open boundary. The [marked simplex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-simplex-rows-ternary-budget-and-fifteen-clock.md) likewise shows that preserving a finite carrier does not identify its quotient observer. Here CRT makes the observer a graph of row-column compatibilities.

## Replay

This replay uses literal cyclic evolution to determine each period, then compares its dyadic part to the four-cell test in 12,480 cases.

```js

function shift(v,n,j){j%=n;return j?((v>>>j)|(v<<(n-j)))&((1<<n)-1):v;}
function orbit(v,n){
 const seen=new Map();let r=0;
 while(!seen.has(v)){seen.set(v,r++);v=v^shift(v,n,1);}
 return [seen.get(v),r-seen.get(v)];
}
function four(v,n,t){
 const P=n&-n,m=n/P;
 return v^shift(v,n,P)^shift(v,n,m*t)^shift(v,n,P+m*t);
}
let trials=0;
for(const n of [6,10,12,20,28]){
 const limit=n<=12?1<<n:800,P=n&-n;
 let s=1;
 for(let i=0;i<limit;i++){
  s=(Math.imul(1664525,s)+1013904223)>>>0;
  const v=n<=12?i:s&((1<<n)-1), [_,T]=orbit(v,n);
  for(let t=1;t<P;t*=2){if((!!four(v,n,t))!==((T&-T)>t))throw Error("four-read decoder");trials++;}
 }
}
let x=[3,4,0,4,3,4,3,4,3,2,1,2,3,4,3,4,3,2,1,2,3,4,3,4,0,4,0,4];
for(let t=0;t<2;t++)x=x.map((v,i)=>Math.abs(v-x[(i+1)%28]));
const v=x.reduce((a,b,i)=>a+(b/3)*2**i,0);
if(v!==((1<<0)+(1<<2)+(1<<22)+(1<<26))||orbit(v,28).join()!=="2,28"||!(four(v,28,2)&1))throw Error("wheel mode");

```
