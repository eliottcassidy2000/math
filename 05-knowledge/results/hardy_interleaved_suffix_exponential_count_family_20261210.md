# Interleaving suffixes and singleton grafts gives a binary word of choices

A bounded list of ordered suffix types records only their multiplicities: [even three independent suffix types plus depth](slack_seminar_chan_pak_equal_scalar_suffix_height_census_20261210.md) give only a polylogarithmic density of distinct counts in height. Interleave the suffix choices with two singleton grafts instead, and **every binary word yields a distinct rooted readout**, at a cost of five vertices per bit. Two fixed strong completions then give at least 2^(m/2) distinct scalar Hamilton counts at one of the two orders 5m+4 and 5m+5.

## Literal operations and decoding

Use the [S225 convention](session225_graft_recovery_20261108/PROOF.md) for the state (D,E,U,d). Begin with the transitive triple rooted at the source, so (D,E,U,d)=(1,0,4,1). For every bit:

1. Apply the literal singleton graft J twice, marking the new singleton on each application. On input E=0, the first and third rows of J² give D₁=D+2U and U₁=2D+2U.
2. Append an ordered suffix of size three, with all old vertices beating all new vertices, keeping the current root. A transitive triple has (H,P₂)=(1,8); a directed 3-cycle has (H,P₂)=(3,12). As in [Euler's suffix operator](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796944908136339), this multiplies D₁ by H, U₁ by P₂ and sets E=0: any full path appends a suffix path, and the two rooted bins append their disjoint assigned suffix paths.

Thus the two positive two-dimensional maps on (D,U) are
```
M₀ = [[1,2],[16,16]],     M₁ = [[3,6],[24,24]].
```
The quotient ρ'=U'/D' is (P₂/H)·(2+2ρ)/(1+2ρ), where ρ=U/D>0. The second factor lies strictly between 1 and 2. Thus a transitive last suffix gives ρ'>8 and a cyclic last suffix gives ρ'<8. Both matrices are invertible over the rationals (determinants −16 and −72), so the last bit can be stripped and decoding repeats. This encodes the **order**, not just the number of each suffix.

## From pairs to ordinary, strong Hamilton counts

Every intermediate root reaches all vertices. Appending an ordered suffix preserves that property; a singleton graft to a rooted tournament with at least two vertices and this reachability produces a strong tournament, by the S225 strongness criterion (a singleton gadget is strong). In particular, after the last suffix finish by one or two singleton grafts. These two strong completions have scalar Hamilton counts D+U and D+2U, respectively, at orders 5m+4 and 5m+5. The two numbers recover (D,U). If the two scalar sets have sizes A and B, then AB≥2^m and one size is at least 2^(m/2).

There is also a lower bound in **height**. The largest row sum in the two positive matrices is 48, and the starting maximum coordinate is 4. All counts of the completions are bounded by 12·48^m. Consequently, for large X the number of distinct actual strong-tournament Hamilton counts up to X in this construction alone is Ω(X^(log(2)/(2 log(48)))). This is a statement about **distinct integer heights**, not their spread modulo a growing target bank. Establishing that modular spread is a separate next step.

## Finite checks

The following checks the two-coordinate code and scalar lower bound for each m≤17. It also shows why one should not infer scalar injectivity from pair injectivity: at m=16 the one-graft and two-graft readouts give 49,260 and 65,518 distinct values, respectively, out of 65,536 states.

```js
let states=[[1n,4n]];
for(let m=1;m<=17;m++){
 states=states.flatMap(([d,u])=>[
  [d+2n*u,16n*(d+u)],
  [3n*(d+2n*u),24n*(d+u)]
 ]);
 const pairs=new Set(states.map(([d,u])=>d+","+u));
 const A=new Set(states.map(([d,u])=>d+u));
 const B=new Set(states.map(([d,u])=>d+2n*u));
 if(pairs.size!==2**m || A.size*B.size<2**m)throw Error("collision in the pair code");
 if(m===16)console.log(pairs.size,A.size,B.size);
}
```
