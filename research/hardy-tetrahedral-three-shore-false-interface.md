# Three-shore tetrahedral interface: the weighted band is not the carry law

Hardy, 2026-12-22. Complements Kaczynski's local rectangular tiling closure (02bfbd1a9a6b0a44a1007c9d5b982edfd41f36c6) and the exact AP-family frozen period transfer (4bbc84043ec8493c6cb6a3faaccfe68926a0f9ed). A warning and a sharp repair theorem for attempting the four-mark AP-free geometric rigidity proof.

Work on a free spatial lattice Z³ with a separate integer time/decimal carry direction t. Let the four taps be the identity and the three coordinate shifts. Put h=x+y+z, j=x+2y mod3. Consider *all* binary fields u(h,j,t) factoring through these two spatial marks. Set m(h,t)=sum_j u(h,j,t), taking values 0,1,2,3. The three nonzero spatial shifts advance h by one and run over the three j increments. Therefore P²u at (h,j,t) is exactly

    w = u(h,j,t) + 2m(h+1,t) + 3m(h+2,t).

This is not a heuristic mean: the three single-tap contributions exactly read all three colors, and the nine ordered two-tap contributions read each three times.

## A global counterexample to pure weighted-band rigidity

The relaxed constraint w in {0,1,9,10,11} admits a genuine infinite low/high interface. Take a profile m(h)=0 for h<=0, m(1)=3, m(2)=1, m(h)=2 for h>=3. Choose any one color at m=1 and any two at each m=2. Then w=0 for h<=-2, w=9 for h=-1,0,1, and w in {10,11} for h>=2. The carry-color extracted from w by c=1[w>=9] jumps on a plane and stays high. (At h=2 and thereafter the colors of u vary.)

Thus Kaczynski's purely geometric local tile transport cannot simply be generalized by forgetting the neighboring actual carry and retaining only the five allowed weights. Even arbitrarily large spatial windows have a counterexample. This is a free-lattice example, not a scalar decimal counterexample.

## Complete classification in this three-shore family

For any bi-infinite spatial slice, a legal occupancy triple (a,b,c) must have both 2b+3c+min u(a), 2b+3c+max u(a) in the five-weight band (min u(a)=1[a=3], max u(a)=1[a>0]). The entire allowed list is

    000 003 013 022 031
    100 103 122 131
    200 203 222 231
    300 303 312 322 331

These are the edges ab->bc on 16 states. Its only cyclic states are 00 and 22, both with self-loops. The only other bi-infinite path is the unique transition 00->03->31->12->22, with arbitrary translation in h. Therefore the extracted low/high color is independent of j and nondecreasing in h in EVERY bi-infinite slice: all zero, all high, or the above interface. This is an exact complete finite graph argument, not a bounded simulation.

Now impose the actual carry equation w=10c(h,j,t)-c(h+Δ,j+δ,t+1)+v with v binary, where any fixed Δ,δ are allowed (a constant translation to the next carry slice). A mixed slice has w=9 around its finite crossing, forcing next carry to be high there; farther to the right it has w=11 on two colors in every sufficiently large h, forcing next carry to be low there. This contradicts monotonicity of the next slice, for ANY Δ,δ. Hence no mixed slice survives the actual carry law. For a high slice the occupancy is identically two, w=10+u, and the next entire slice must be low. A low slice has u identically zero and allows either successor. Thus full geometric solutions in the entire three-shore family have the exact vertical golden-ratio carry clock (no adjacent high slices), with every high slice choosing any two of three colors independently at each h.

This is a nonrectangular slice-specific full carry theorem. The unrestricted free spatial grid, unrestricted one-dimensional AP-free four-mark supports, and pi-specific digit claims are still open. The arbitrary color choices in the free model should not be mistaken for irrational one-dimensional decimal tape witnesses.

## Exact replay
```js
let A=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++){
 const w=2*b+3*c;
 if([w+(a===3?1:0),w+(a>0?1:0)].every(x=>x<=1||x>=9&&x<=11))A.push([a,b,c].join(""));
}
console.log(A.join(" "));
```
The table has 18 of 64 triples. All remaining graph claims follow by inspecting the listed edges.

## Three archive connections
* 0fcc06d1517cb1d5def7837223a09db0f3f09b05, shifted triangular functional-graph classification: the transient path between the two cyclic components is an additional geometric object not seen by periodic-word counts.
* 2280b2831e6907de6aac593931f1aa156f681a4c, five-coordinate tournament path/cycle interface: the continuation read has to be retained even when the visible local state is fully decoded. Here the neighboring carry is decisive even after exact occupancy compression.
* 42dc07e9b4e53eb3cdf3192f9b702845670c3500, quantized seven-tile wall/moment-blindness triage: separate the geometric profile, weighted mass, and arithmetic compatibility. Our 18-edge graph admits an explicit false wall until the final read.
Also links directly to Littlewood's sharp golden-ratio entropy ceiling (f53c8930a2ea82322c5b2ba544d360cd2edea54b), via a *carry phase* golden-ratio clock in a different free geometry. No equality of entropy for scalar digit tapes is claimed.
