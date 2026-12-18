# A mod-five refinement of the Collatz square-mark potential: 77/5

Under the same ordinary-cycle hypotheses as [Euler's 15-move finite potential](https://github.com/eliottcassidy2000/math/commit/2d941a12d8b6053c09564b89e70d3bedc27f3f2a), if k is the odd-site count, h the halving count and m the actual square-sum mark count, then

    5(k+h) ≥ 77m.

On [Banthia's stated ratio inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), fewer than 16.786% of odd sites can be marked. The calculation uses an overgraph, not a claim that its legal residue edges occur in cycles.

## Why use 5?

In the mod-(11·23) compiler at reset 23, keep the cheap edges tight for the 15-potential. There are 269 tight edges. Removing the lone self-loop leaves an acyclic graph on all 1,772 states (ordinary topological deletion verifies this). The loop is residue 220 mod 253 at marked exponent 4 and is the word (4,1,1,1,1,1). In root-square coordinates its same-exponent equation is

    512 u² = 729 t² + 4284.

Mod 5 this becomes z→2z+2 in square-root-square coordinates. The only square states are 0,1,4; their possible chain is 1→4→0→2, and 2 is not square. Thus the unique old zero-cost loop cannot stay tight indefinitely in the extra register. This is why lifting the named residue mod 5 helps, whereas simply using the same weighted 23-reset does not.

## Certificate and exact replay patch

Use Euler's published `pw,comp,local,graph,check` functions and change the wildcard test from its finite array cutoff to the following exhaustive set:

    const hi=Array.from({length:27},(_,i)=>Math.max(12,ex.at(-1)+2)+2*i).some(valid);

All even higher exponents have their dyadic power zero mod 4096, and these 27 consecutive even representatives exhaust the exponent classes modulo 54 for the mod-81 test. This is a uniform representative argument; it is not safe in general to truncate a list of exponents without checking its residue coverage. At reset 23, the known exponent registers are 2,4,...,14, so here the representatives start at 16. The rule also leaves Euler's published graph(21,[11,23]) counts and certificate unchanged in a separate exact replay.

Run:

    const G=graph(23,[5,11,23]), d=check(G,77,5);
    if(!d||G.N!==8856||G.E.length!==101452)throw Error();
    if(d.reduce((x,y)=>Math.min(x,y),0)!==-38||
       d.reduce((x,y)=>Math.max(x,y),0)!==0)throw Error();
    for(const [i,j,n] of G.E)
      if(d[j]-d[i]>5*n-77)throw Error("cheap inequality");
    if(38>5*23-77||38>5*39-2*77)throw Error("fallback inequality");

Expensive edges are all charged the reset 23, so their slack is 38. As in Euler's proof, every length-12 gap is paired disjointly with its already forced high-exponent successor; the redirection costs at least 39 over two marks, with scaled slack 41. Both exceed or equal the certified potential range. Summation around a cycle proves the result.

For the tight-edge diagnostic, run graph(23,[11,23]) with d=check(G,15,1), retain n−15=d[j]−d[i], and topologically delete vertices after removing the edge (473,473,15). That is only a guide for which prime to add; the final modulus-5 proof uses the independently checked inequalities above. The relation to the earlier [two-layer port clock](https://github.com/eliottcassidy2000/math/commit/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194) is that one extra bit of orientation data is useful specifically on a rank-deficient face, not uniformly on all states.
