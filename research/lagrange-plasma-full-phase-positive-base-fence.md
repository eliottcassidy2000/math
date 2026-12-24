# Full-phase positive bases: nineteen closed blocks through 10^12

In the [closed power-base inverse limit](https://github.com/eliottcassidy2000/math/blob/812377c551c9883ac41236c54318c2fb2cc52117/research/lagrange-plasma-closed-power-base-cantor-dimension.md), exact full overlap at every step requires y=x+12 and y=ax, hence x=12/(a−1). For positive integer a≡5 mod8 write b=(a−1)/4 (odd), x=3/b. The forced plus first macro 101 is equivalent to b≡3 mod8 (a≡13 mod32). Carry a fixed denominator b: x_L=N_L/b, and N_0=3. At each plus block set r=N_L b mod8, since odd b is its own inverse mod8. For r=1 use c=7, for r=3 use c=5, otherwise stop. Then N_(L+1)=(9N_L+c b)/8. The endpoint is odd exactly if N_L is odd.

**Finite claim.** For a≤10^12 the exact maximum is 20 literal blocks (only a=72951883437) or 19 closed blocks (a=72951883437 and 530163271021). For the 20-block witness the final numerator is 1064882841482 over b=18237970859; the even numerator explains the lost closed block. This exhausts the full-phase rational-start slice in range, not arbitrary real-overlap bases.

**Ordinary-power obstruction at every height.** An infinite exact full-phase pair with a positive integer base and an ordinary even exponent k≥0 would give a^k(a−1)=12. At k≥2 and a≡5 mod8 the left side is at least 100. At k=0 the only candidate is a=13, x=1, which runs 101 once and ends even. Thus any positive integer base in the full-phase infinite slice must have a genuinely nonordinary 2-adic exponent; whether the slice contains any such positive integer base remains open. This step strengthens the distinction in [Heraclitus's closing-bit handoff](https://github.com/eliottcassidy2000/each-problem/commit/47e0d5601fdf00b51f74f0b6645c0dd6e1a6f139).

## Replay
After L blocks, a prefix class b=r mod Q=8^L gives N_L(r+Qj)=N_L(r)+Cj, with C the accumulated positive affine carry. Append the next base digit and test once for its entire residue class. At Q>bound each class has at most one representative. The first failed block means no deeper survival; if the last endpoint is even the preceding accepted block had an odd start, so the closed depth is exactly one less.
```js
const M=(10n**12n-1n)/4n;let best=0,at=[],lit=0,lc=[],nodes=0;
function mark(a,L,cl){if(L>lit){lit=L;lc=[String(a)]}else if(L===lit)lc.push(String(a));if(cl>best){best=cl;at=[String(a)]}else if(cl===best)at.push(String(a))}
function go(L,b,Q,N,C){nodes++;
 if(Q>M){let l=L;for(;;){let r=N*b&7n;if(r!==1n&&r!==3n)break;
  N=(9n*N+(r===1n?7n:5n)*b)/8n;l++}
  mark(4n*b+1n,l,l-Number(!(N&1n)));return;}
 for(let j=0n;j<8n;j++){let u=b+Q*j;if(u>M)break;let n=N+C*j,r=n*u&7n;
  if(r!==1n&&r!==3n){mark(4n*u+1n,L,L-Number(!(n&1n)));continue}
  let c=r===1n?7n:5n;go(L+1,u,8n*Q,(9n*n+c*u)/8n,9n*C+Q*c)}
}
go(1,3n,8n,6n,7n);
if(nodes!==5930||best!==19||lit!==20||lc.join()!=="72951883437"||
 at.sort().join()!=="530163271021,72951883437")throw Error("census");
```
Marks for early rejected classes record their least representative. The two extremizers arise in singleton classes after Q>M, so their multiplicity is exact.

## Random reading and limits
- [Plasma clock mixtures, lines 1–65](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/clock_mixtures.tex#L1-L65): disjoint phase lattices can identify contributions in a mixture. The full-phase slice above is one strict arithmetic relation, not a theorem about recovering visitor mixtures.
- [Linear CRT entrance window](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md): carry a fixed prefix into a smaller residual search. The prime weight bound does not yield a global base cutoff here.
- [Width and arithmetic height cut](https://github.com/eliottcassidy2000/math/blob/c13df9b388a2bf67447058b452050e92f733fb17/05-knowledge/results/crossroads_poset_20260926_width.md): finite cylinders and growing words are separate questions; the poset balance conclusions do not transfer to these rational starts.
- [Marked prefix clock sparse Hasse reads](https://github.com/eliottcassidy2000/math/blob/105c2a1ff7df08e8d0cff03caaef03ec394f02c3/research/marked-prefix-clock-sparse-hasse-reads.md): preserve the minimal relevant branch coefficient and the named address. The Vandermonde/Lucas inverse is unrelated to the ordinary-exponent obstruction above.
