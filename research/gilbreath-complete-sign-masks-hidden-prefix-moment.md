# Gilbreath: complete signs can miss a height; the first moment repairs the four-gap fiber

Euler's [two consecutive-prime comparisons](https://github.com/eliottcassidy2000/math/blob/acee7c87c0ddf5f77c7f16c3be9843bc248f5eae/research/gilbreath-level-marked-carry-wheel-mask-short-prime-aliases.md) separated total and level-marked borrows. Here the observation is stronger: record the **individual** signs (including ties), both endpoint half-gaps, span, each gap modulo a power of two, and every designated occupied residue set of the cumulative half-gaps. Even this can miss the height. The integer prefix first moment, or its minimal needed precision, repairs exactly the missing coordinate at width four.

## Genuine consecutive primes: full signs, not just row totals

Both tapes are consecutive (including absence of intervening primes):
```
2868707 2868713 2868773 2868779 2868787 2868793 2868799
4976057 4976063 4976107 4976113 4976137 4976143 4976149
```
The half-gaps are (3,30,3,4,3,3) and (3,22,3,12,3,3). The endpoints are (3,3), the full span is 92, and the halves agree coordinatewise modulo 8. Their relative cumulative half-gap occupancy sets at 3,5,7 are respectively {0,1}, {0,1,3}, {0,1,3,4,5}. The complete concatenated tape, with signs of right minus left, in row order, is exactly `+-+-00-0-+-+0-+`. Apices are **25 and 1**. The masks at 11 and 13 are not asserted equal.

The algebraic family behind the pair is (A,A+L,A,A+R,A,A) with L>2R>0. Its rows are (L,L,R,R,0), (0,L-R,0,R), (L-R,L-R,R), (0,L-2R), (L-2R). Transfer M from R to L while keeping R>M. The span and complete signs do not change, and the apex increases by 3M. Only two cumulative sites move. The pair uses A=3, L=19, R=9, M=8.

Exact verification of the prime lists and signs:
```js
const inputs=[[2868707,[3,30,3,4,3,3]],[4976057,[3,22,3,12,3,3]]];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const ans=inputs.map(([p,h])=>{
  const P=[0];for(const v of h)P.push(P.at(-1)+v);
  const listed=P.map(x=>p+2*x), actual=[];
  for(let t=p;t<=listed.at(-1);t++)if(prime(t))actual.push(t);
  if(String(actual)!==String(listed))throw Error("nonconsecutive");
  let z=h.slice(),s="";
  while(z.length>1)z=z.slice(1).map((v,i)=>{let d=v-z[i];s+=d<0?"-":d>0?"+":"0";return Math.abs(d);});
  const key=[h[0],h.at(-1),P.at(-1),h.map(v=>v%8).join(),[3,5,7].map(q=>P.reduce((m,x)=>m|(1<<(x%q)),0)).join(),s].join("|");
  return {key,s,a:z[0]};
});
if(ans[0].key!==ans[1].key||ans[0].s!=="+-+-00-0-+-+0-+"||String(ans.map(x=>x.a))!=="25,1")throw Error("wrong replay");
```

## All finite wheel banks, with sharp dyadic loss at width four

Let M=2^k, k>=1. Specify any finite bank W of odd primes, enlarging it to contain 3. Choose positive integers A,B,C with B>M and C>B+1. Start with
```
h = (A, A+B,   A+B+C,   A+C-1)
g = (A, A+B-M, A+B+C+M, A+C-1).
```
Their full sign tapes agree, with rows (++-), (+-), (-). For h the first two difference rows are (B,C,B+1) and (C-B,C-B-1). For g they are (B-M,C+2M,B+1+M) and (C-B+3M,C-B-1+M). Hence the apices are 1, 1+2M. Equality of the top rows modulo M and of each subsequent row modulo M also follows directly. The changed cumulative coordinate is just P2, moving by -M; the stationary ones are P0=0, P1=A, P3=3A+2B+C and P4. They satisfy P4=2(P1-P2+P3)-1.

Choose residues for (P1,P2,P3) modulo each q in W:
- q!=3: (-M,0,0);
- q=3, M=1 mod 3: (-M,0,0);
- q=3, M=2 mod 3: (-M,0,-M).

The change of variables from (A,B,C) to (P1,P2,P3) is triangular unimodular. Solve by CRT, then choose A>0, B>M, C>B+1 independently in the resulting progressions. Both the original and moved site are already occupied by stationary sites. Thus the two masks on W agree. Modulo 3 the union consists of exactly {0,-M}, since P4=0 there. Modulo 5 it has at most three residues, by the same residue prescription if 5 is in W (add 5 at the outset). At p>=7 the union has at most six sites and cannot cover F_p. At 2 the **prime** offsets, twice the half-gap cumulative offsets, are all even. Thus the two templates are jointly admissible on all prime wheels. They are not claimed prime-realized.

For k=3 and W={3,5,7,11,13}, one instance is h=(15007,15023,20020,20003) and g=(15007,15015,20028,20003). Their occupied half-offset sets are identical at those primes, and their apices are 1,17.

**Sharpness.** On any common complete sign tape of width four the apex is a fixed integer linear form in the four gaps. Use sign +1 at a tie in both inputs, which gives the correct zero value there. Reduction mod 2 makes all four coefficients 1, by the mod-2 Pascal stencil at depth 3. If endpoints and total are fixed, the edit is (0,t,-t,0); for congruence modulo M, t is a multiple of M. The apex moves by an even multiple of M, so positive discrepancy 2M is optimal. Width at most three has no free coordinate at all with endpoints and total fixed.

## One moment repairs the width-four quotient

For width four, fixing endpoints a,d and total S fixes P0,P1,P3,P4. Put T=P1+P2+P3+P4. Its change is exactly the change in P2. Hence T recovers the whole width-four tape given the endpoints and span. In the displayed sign chamber the apex is a-b+c-d = 4a+5S-4d-2T. In an arbitrary fixed sign chamber its dependence on T is also affine, and only that one weighted read is needed.

Two tapes in this fiber have the same **residue histogram with multiplicity** at q iff T agrees modulo q. Occupied residue sets are weaker, because both old and new residues can already be occupied. Thus for the width-four quotient the full residue histogram can be replaced by a single modular first moment at each prime. In particular, let P be the product of selected odd primes and let the two tapes agree gapwise mod M. The modular reads determine the center gap exactly when the feasible interval for that gap contains at most one candidate of the observed residue class modulo MP; interval width strictly less than MP guarantees this. This is an exact CRT criterion for recovery from those residue and interval data, not a guarantee that extra sign or primality constraints cannot remove more candidates. If selected histogram primes must also be retained in the hostile construction, take M replaced by M times their product and at q=3 dividing this larger edit set (P1,P2,P3)=(0,0,0), so P4=-1. The same construction works with identical histograms there.

This sharpens the [all-precision dyadic ramp](https://github.com/eliottcassidy2000/math/blob/7a92f9aedecf2dc6ed461525c0fd81af1423f613/research/gilbreath-all-precision-quadratic-ramp-sign-tape-alias.md) by preserving both endpoint gaps and span; it does not resolve the fixed prime-2 wall. Source-first starting point: [atlas on Pascal boundary traces and integer lifts](https://github.com/eliottcassidy2000/abstract-structures/commit/1a1b51a52ad370574e8705386062e029b10d3af0).

### Independent archive lenses

- [Ternary Golay centroid](https://github.com/eliottcassidy2000/math/commit/ad78c83844227163f92d8b3a9e74e7526a0c5e8e): antipodal symmetry kills the first moment, while the rank-one second moment reads the marked coordinate line. Here the first moment already works because exactly one site moves. A two-site edit can cancel it, as opposed to the width-four fiber.
- [Neményi puncture loops](https://github.com/eliottcassidy2000/math/commit/092ad1cd1509176674a32afd2edfeaeef9305c71): subset probes give real pressure readings and one Fano line becomes independent over the reals. In the signed stencil, mod 2 likewise cannot read the integral magnitude, but the missing report is only one scalar.
- [Pell/Mondrian ports](https://github.com/eliottcassidy2000/math/commit/d651f6af261222866ec0b895cd51c3de26a3828e): mixed output changes (+1,-2) give a small balanced-port discriminator. The present moves (-M,+M) instead conserve span exactly; the stencil, not the sum, measures their difference.
