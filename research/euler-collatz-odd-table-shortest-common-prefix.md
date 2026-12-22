# Exact odd-table compiler for shortest shared Collatz prefixes

This extends [the exact capacity theorem](https://github.com/eliottcassidy2000/math/commit/b8706db6ca66b7c54446083aa08240e5710cafb5). On the plus rail a reverse block of cost a≥1 sends y to (2^a y−1)/3. It is an odd forward step followed by a−1 halvings. Given positive endpoints congruent modulo 3^h and prime to 3, every sequence of h such reversals legal for one endpoint is legal for all. Differences lose one ternary digit per block. There is no need for a leading pure-even segment on the new starts when minimizing the prefix length.

Let D_h(y) be the exact minimum cost of h reverse blocks from y, allowing any last residue. The address is y mod 3^h, with D_0=0 everywhere and D_h infinite on nonunits for h≥1. For the unit-preserving variant T_h use y mod 3^(h+1), and T_0=0 on nonzero residues mod 3, infinity at zero. It represents the extra requirement that the new start after the h reversals remain prime to three.

On either odd-modulus table m use P=φ(m), y_j=2^j mod m, j periodic modulo P, enumerating the units. At even j put A_j equal to the prior-stage cost at (y_j−1)/3, and at odd j put it infinite. Since offsets a≥1 correspond to moving forward a columns on that orbit, the optimum at y_j is min_{j<k≤j+P}(k−j+A_k). A larger offset has a period-shorter copy at lower cost. On a doubled table the strict suffix minimum of k+A_k computes every answer in a single backwards pass. Terms beyond j+P can be included since their closer copies always win. Keep a minimizing k to reconstruct the word; in addition the known optimum values suffice to recover the first offset by traversal. Dividing by two as a unit mod m gives the reverse orbit in constant memory beyond the cost arrays. The same costs work on the minus rail by negating addresses; legal positive reverse blocks remain positive on either rail.

Example: endpoints 11 and 38 have optimal length three-odd prefix 101100 (six steps), with reverse offsets (3,1,2), giving predecessors 25 and 89. Greedily taking the first legal offset that preserves a unit until the last step gives offsets (1,4,2), costing seven. A short prefix is a transport certificate, not a descent condition at its predecessors.

The unit-preserving worst costs through h=16 are 4,7,10,12,14,17,19,21,23,25,27,29,31,33,35,37. In particular concatenate blocks of 16 to get at most (37/16)h+25/8 total steps for h common odd steps with a unit left at the end when endpoints are congruent modulo 3^(h+1). For endpoints only congruent modulo 3^h, run unit-preserving blocks until the final block and use the ordinary version there; its cost is no larger than the corresponding unit-preserving maximum. Thus the same bound holds with no extra terminal-unit requirement at exact capacity. Before that last block the remaining endpoints are congruent modulo 3, so leaving one a unit also leaves all units. This is a uniform upper bound, not a proof of the optimal asymptotic rate.

Replay for the unit table:
```js
let old=new Uint8Array([255,0,0]),result=[];
for(let h=1;h<=16;h++){
 let m=3**(h+1),p=2*m/3,arr=new Uint8Array(m);arr.fill(255);
 let y=1,best=Infinity,w=0;
 for(let j=2*p;j>=0;j--){
  if(j<p){let d=best-j;if(d>254)throw Error("infinite");arr[y]=d;w=Math.max(w,d);}
  if(j%2===0){let a=old[(y-1)/3];if(a!==255)best=Math.min(best,j+a)}
  y=(y+(y&1)*m)/2;
 }
 result.push(w);old=arr;
}
if(result.join()!=="4,7,10,12,14,17,19,21,23,25,27,29,31,33,35,37")throw Error("replay");
```

Archive routes: the [Pascal–Lyapunov odd-table sheets](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637) supply the cyclic table order; the [minimum-height two-edge representatives](https://github.com/eliottcassidy2000/math/commit/01c0ac55d52259d1cb4e06a242b82e03cd8591f9) motivate retaining the minimizing predecessor label; the [displacement-specific accepting-state trim](https://github.com/eliottcassidy2000/math/commit/78ab6f9258ed54a3c66faf7ba88952e674597fa0) suggests distinguishing the ordinary and terminal-unit boundary states.
