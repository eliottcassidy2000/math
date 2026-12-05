# Twin-prime centers, reused gaps, and the finite wheel for gap words

The user's sequence is [A014574](https://oeis.org/A014574) with an extra initial 2: a center c has c−1 and c+1 prime. The [prior affine prime-drift theorem](../../../01-canon/theorems/THM-2413-prime-index-affine-drift-and-twin-center-weld.md) gets these centers as the zero increments of p_i−2i. The appended seed 2 is not a prime midpoint. The computational question is about the gaps [A053319](https://oeis.org/A053319), not the individual primes.

## The first failure and the selector

All gaps reuse an earlier listed value through the center 312. At 312→348 the gap is 36, not a center since 35 is composite. Between those two centers the candidates 318,324,330,336,342 fail by 319=11·29, 325=5·65, 329=7·47, 335=5·67 and 343=7³, respectively. The next new record gap 348→420 is 72, which is reusable again. There is no permanent phase switch at 36. The record gap 210 occurs at 5880→6090 but is not reusable, because 209=11·19.

For c≥6 choose the least positive g∈6Z such that c+g±1 pass trial division up to the appropriate square roots. The mod-30 wheel first restricts centers to 0,12,18, with cyclic jumps 12,6,12. Larger primes eliminate candidates. Gap reuse is a separate test, namely g±1 prime (the adjoined early 2 aside). An exact sieve through 10^7 gives 27,126 reusable and 31,854 nonreusable transitions including the seed edge. The census makes no claim about limiting frequencies.

Replay:
    const B=10000000,S=new Uint8Array(B+2);
    S[0]=S[1]=1;
    for(let p=2;p*p<=B+1;p++)if(!S[p])
      for(let j=p*p;j<=B+1;j+=p)S[j]=1;
    let last=4,total=1,reused=1,first=null;
    for(let n=6;n<=B;n+=6)if(!S[n-1]&&!S[n+1]){
      const g=n-last; const ok=g===2||(!S[g-1]&&!S[g+1]);
      if(ok)reused++;else if(first===null)first=[last,n,g];
      total++;last=n;
    }
    console.log({first,total,reused});

## A finite grammar for any proposed gap word

For cumulative offsets d_0=0<d_1<...<d_k, the endpoint families are c+d_i±1. At each prime p, remove residues −d_i±1. If these fill F_p, sufficiently large centers cannot realize the word even without asking that it be consecutive. If none fills, the following converse is conditional on the Dickson prime-tuples conjecture. To make the selected centers consecutive, give each skipped interior multiple of 6 its own CRT prime larger than d_k+2, and force that skipped center minus one to vanish mod its assigned prime. Such primes do not divide any of the chosen endpoint shifts minus that skipped shift. Combine these congruences and c≡0 mod 6, then apply Dickson to the endpoint linear forms on this progression. At primes dividing the progression modulus the endpoint forms are nonzero, and at all other primes admissibility is unchanged. Thus admissibility exactly characterizes infinite repetition of a fixed consecutive gap word, *conditional* on Dickson. In particular every single positive multiple of 6 is admissible (choose c=0 mod 2 and 3; at p≥5 there are at most four forbidden residues). This would give infinitely many failures of reuse at the fixed gap 36. See [Tao–Ziegler's formulation](https://par.nsf.gov/servlets/purl/10527571#page=1).

For one gap g the surviving fraction at prime p is 1−ν_p(g)/p, where ν_p(g)=|{−1,1,g−1,g+1} mod p|. For odd p≥5 its values are 2 if p|g, 3 if g≡±2, and 4 otherwise. These exact finite densities multiply by CRT, but the excluded interior terms and the full primality tests are separate. The pair-first and Euler-gcd comparisons both need this distinction.

If a step g is repeated, let r be the number of selected centers. At p∤g write d for the least positive representative of 2g^−1 mod p. The forbidden residues are two cyclic intervals of length r separated by d. They fill the circle exactly when r≥max(d,p−d). Thus for g=36, mod 5 rules out two consecutive copies of the gap once the endpoints exceed 5. A single 36 is actual. For g=30, mod 7 has d=1 and allows at most five centers, i.e. four copies of the gap. Five centers are admissible (for p≥11 at most 10 residues are forbidden; all smaller primes have been checked). Four repeated gaps of 30 are therefore conditionally attained infinitely often, unconditionally impossible to exceed outside the small-prime range. A sieve through 10^7 sees three consecutive 30s starting at 175962.

## The six-prime signed relay has an exact square-sum image

When g=d−c is reusable and c,g are distinct multiples of 6, the four primes c±1,g±1 give Goldbach decompositions of d−2,d,d+2, with two different decompositions of d on the opposite sign choices. Keep which sign came from which pair. For each central Goldbach pair p+q=d, the square-sum graph contains the edge {4pq,(p−q)²} with sum d². The semiprime label scaled by four is nonsquare and can be distinguished from the other vertex. Thus two complementary pairings produce two distinct edges at the same square level. At 72→102, g=30, the two central decompositions are 71+31 and 73+29, giving edges {8804,1600} and {8468,1936}, both of sum 10404. This is a marked arithmetic transfer, not a claim that an arbitrary pair of square-sum edges comes from twin primes or that Pollock can use the same move.
