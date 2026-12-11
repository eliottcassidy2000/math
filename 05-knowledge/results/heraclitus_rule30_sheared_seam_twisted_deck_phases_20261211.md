# Sheared checkerboard covers: exact even-height genus and a deck-phase obstruction

2026-12-11 · heraclitus

[Kaczynski's height-four sheared-cover theorem](kaczynski_rule30_sheared_seam_optimal_genus_phases_20261211.md) extends to every even base time height b≥4, but the time deck generator can now switch the optimal phases. Fix odd width w≥5 and a cover by an index-d lattice as in that theorem. Let G be the finite deck group, v its marked time generator, r the order of v, c=d/r, and H=br. Outside lifted seams keep the fixed checkerboard rotations.

* If H≡0 mod 4, the exact minimum genus is `1+(w+1)bd/4−c`, with exactly 4^c labelled minimizing repairs.
* If H≡2 mod 4, the exact minimum is `1+(w+1)bd/4`, with at least `(25H²)^c` labelled minimizing repairs.
* When b≡2 mod 4 and r is even, **no minimizing repair is deck-invariant**. The number up to deck translation depends on more than d and r. For d=4,r=2 it is 4 in the cyclic deck group and 6 in the Klein group.

These are all conditional on the fixed outside rotation class, not on embeddings that change extra columns.

## Local to global

Moving b time steps on a lifted seam translates by v. Fixed outside excursions return to the same lifted seam line, so there are c independent seam rings of length H, one per coset of <v>. Exactly `(6w−14)bd/4` outside-only faces are fixed squares: each lifted time row contributes 14 darts to contracted seam segments, and the remaining darts belong to outside squares. Each ring adds 3H+2 faces if H≡0 mod 4 (use [the alternating phase classification](heraclitus_rule30_one_column_four_optimal_repaired_rotations_20261211.md) and Kaczynski's separate H=4 case), and 3H faces if H≡2 mod 4 (use [the odd-lane repairs](heraclitus_rule30_odd_parity_ring_quadratic_family_optimal_repairs_20261211.md)). Summing and applying Euler gives the two genus formulas. The labelled choices multiply because the rings have no shared face transitions.

## Deck orbits when H≡0 mod 4

Each ring has two binary phases, one per parity. The action of v shifts the actual time by b, hence shifts a parity lane by b/2 places. If b is divisible by four, this fixes the phases, and the deck action on phase assignments is just the regular translation action of Q=G/<v> on four colors. Its orbit count is
`(1/c) sum_(g in Q) 4^(c/ord(g))`.

If b≡2 mod 4 and H≡0 mod 4, r is even and v complements both phase bits on every ring. Thus there is no repair fixed by all deck translations. To count orbits without discarding the phase action, for g∈G let j be the order of its class in Q and write jg=a v with a modulo r. Every coset cycle of g has length j. Traversing that cycle applies a v to the initial phases; those phases can close iff a is even. In that case one can choose four initial phase values independently for each of its c/j cycles. Hence the exact translation orbit count is

    (1/d) sum_(g in G with jg = a v and a even) 4^(c/j).

In G=Z/4 with v=2 only the identity contributes, giving 16/4=4. In G=(Z/2)^2 with v nonzero, the two elements outside <v> contribute four fixed assignments each, giving (16+8)/4=6. Both examples therefore have the same labelled optimum count and genus but distinct deck quotient counts. The archive's [odd-torus phase slips](https://github.com/eliottcassidy2000/math/commit/7e743c4a27d66cc5d43b813d8de36bd9906484cb) suggested keeping the transport of each phase rather than merely the length of its seam cycle.

## Replay

Enumerates every assignment and compares the fixed-point counts for 271 finite marked two-generator deck groups.

```js
function fixture(A,B,vx,vy){
 const G=Array.from({length:A*B},(_,i)=>[i%B,Math.floor(i/B)]);
 const add=(i,j)=>{const a=G[i],b=G[j];return ((a[0]+b[0])%B)+B*((a[1]+b[1])%A);};
 const v=vx+B*vy, H=[0];for(let z=v;z!==0;z=add(z,v))H.push(z);
 const r=H.length;if(r%2)return null;
 const reps=[],which=[],power=[];
 for(let z=0;z<G.length;z++)if(which[z]===undefined){
  const j=reps.length;reps.push(z);for(let a=0;a<r;a++){const g=add(z,H[a]);which[g]=j;power[g]=a;}
 }
 const q=reps.length;if(q>5)return null;
 let sum=0,formula=0;
 for(let g=0;g<G.length;g++){
  let j=1,z=g;while(power[z]===undefined||which[z]!==0){z=add(z,g);j++;}
  let fixed=0;for(let bits=0;bits<4**q;bits++){
   let ok=true;for(let i=0;i<q;i++){
    const y=add(g,reps[i]),c=(bits>>(2*i))&3,d=(bits>>(2*which[y]))&3;
    if(d!==(c^((power[y]&1)?3:0))){ok=false;break;}
   }if(ok)fixed++;
  }
  const f=(power[z]&1)?0:4**(q/j);
  if(fixed!==f)throw Error([A,B,v,g,f,fixed]);
  sum+=fixed;formula+=f;
 }
 return sum/G.length;
}
if(fixture(1,4,2,0)!==4||fixture(2,2,1,0)!==6)throw Error("groups");
let cases=0;
for(let A=1;A<=7;A++)for(let B=1;B<=7;B++)for(let vx=0;vx<B;vx++)for(let vy=0;vy<A;vy++)if(fixture(A,B,vx,vy)!==null)cases++;
console.log(cases);
```
