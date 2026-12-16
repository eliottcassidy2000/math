# A third mixed Pascal block: sharp cap 770 and indefinite extension

**PROVED / FINITE-EXACT (admissibility only).** Keep the alternating–full width-eight pair on letters 1 and 5 from the [mixed seam](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md). Use one common positive integer filler C and amplitude K, with 3 not dividing C. Append a width-eight translated Pascal mask on a positive integer letter c. Require the first strict exceedance over the initial gap at each of the first two block origins to occur at depth eight, and require all 25 joined addresses to be admissible. The minimum possible largest gap is **770**, uniquely attained by (C,K,c)=(10,40,19) and an even-site alternating third mask. Thus the original cap-210 pair itself survives: no ratio change from its optimum is necessary.

The three blocks are (50,10)^4, (210)^8, (770,10)^4. The first hits are 160 over 50 and 560 over 210. The 25 positions pass every prime wheel. One shared origin for wheels through 23 is 171266351 modulo 223092870; there are exactly 1440 such origin classes. A prime above 25 cannot be filled by 25 positions.

## Why only the wheels at 5 and 7 are needed for the lower bound

Dividing steps by the unit C modulo 3, a safe full marked block must have marked step 0. A safe proper Pascal mask must be alternating with marked step -1: step +1 everywhere fills the wheel, and two successive equal nonzero steps fill it too. A proper mask with marked step 0 still has at least two unit filler steps and fills the wheel. The existing pair forces K=C mod 3 and a unique safe starting residue 2 in this normalization. Each block returns to its starting residue, so a full third mask is required for c=2 mod 3 and an alternating third mask starting with a mark for c=1 mod 3. The case c=0 mod 3 is impossible.

A block beginning with a mark has first-column values at depths 1 through b-1 equal to zero except for the first difference Ka in the alternating case (a is its letter). At depth b, with a right neighbor starting on a mark of letter d, the first-column value is |d-a|K. For a full block, the first difference row on the b+1 cone is zero except its last entry. For an alternating block, it is constant Ka except its last entry Kd; the second difference leaves only the last entry. A single nonzero last entry propagates intact to the apex. Thus the two strict hits require C<3K and |c-5|K>C+5K, or c>=11 and (c-10)K>C. Later gaps cannot change these hits.

Parity forces C and K even. Modulo 5, the full block of step C+5K forces C=0 mod 5; then the four first-block marks force K=0 mod 5. Write u=C/10 and v=K/10. Modulo 7 the full block forces u=2v mod 7. Under cap 770, u+11v<=77, so 1<=v<=6. Together with u<3v, u=v mod 3 nonzero, these inequalities leave only (u,v)=(1,4): v=1 fails the mod-3 condition, v=2 gives only u=4 which fails it, v=3,6 are zero mod 3, and v=5 gives u=3,10 below the cap, neither congruent to 5 mod 3. The possible letters are 11,13,14,16,17,19. The three full masks (11,14,17) all have nonzero step modulo 7. Appending the alternatives (13,16,19) produces respectively 7,7,6 visited residues, including the prefix. This proves the lower bound. The replay checks the remaining prime wheels at the survivor.

## A short general test, with seam addresses retained

Put k=b/2, A=2C+K, B=C+5K, D=2C+cK, and center position zero at the first seam. For each prime p take the union of the following progression sets modulo p, **without restarting at either seam**:

- -kA+jA for 0<=j<=k, and -kA+C+K+jA for 0<=j<k;
- jB for 0<=j<=b;
- for an alternating third block: bB+jD for 0<=j<=k, and bB+C+cK+jD for 0<=j<k;
- for a full third block instead: bB+j(C+cK) for 0<=j<=b.

The prime is an obstruction exactly when the union fills the wheel. For a progression x+jh, 0<=j<=n, testing a residue r costs a single inequality: if h is nonzero mod p, the least representative of (r-x)/h mod p is at most n; otherwise test r=x mod p. For any fixed ratio and third letter, this also gives an interval calculation of bounded size **per prime**, independent of width: first normalize by the fixed scale when it is a unit. For p<=b+1 a nonzero full step already fills the wheel; for the remaining primes, split each progression at integer multiples of p, then sort pieces by residues modulo the least common multiple of the fixed nonzero steps. In each residue class the pieces are ordinary intervals and coverage is interval union. In the exceptional p<=b+1 dividing the fixed full step, direct evaluation is over a bounded p. This is the residue-register idea from the [atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision): keep the seam translation; independent reports of nonempty complements do not preserve compatibility. Compare the [zero-filler transport](https://github.com/eliottcassidy2000/math/blob/17e9448d6870a59ed5f586b56c3a952f6bebebef/research/gilbreath-zero-filler-tight-wheel-transport-and-physical-palette.md), where prime-by-prime seam lifting also keeps a marked state.

## An infinite extension of the survivor, with no bound on later heights

Keep C=10 and K=40 permanently. After j blocks have been built, append a full block of gap 10(1+4c), with c chosen so that 1+4c=0 mod every odd prime up through the new number of positions, (j+1)b+1. These are compatible congruences, including c=2 mod 3. Increase c arbitrarily within the resulting progression so that the new mark jump exceeds the previous initial gap. The first-hit argument applies to each new seam. For each checked prime the appended positions all equal the old endpoint modulo that prime. A newly checked wheel could not have been full before, by the old cardinality bound. This inductively preserves admissibility and gives an infinite list of distinct marked letters with a first hit at every seam; every prime has a permanently missing residue. It does **not** give a bounded alphabet or gaps, one ordinary integer origin avoiding all primes, actual consecutive primes, or a proof of Gilbreath.

## Replay (Node.js)

```js
const P=[2,3,5,7,11,13,17,19,23];
function tape(C,K,c,b=8) {
 return Array.from({length:3*b},(_,i)=>i<b?(i%2?C:C+K):
  i<2*b?C+5*K:c%3===1&&i%2?C:C+c*K);
}
function residues(g,p) {let x=0;const R=new Set([0]);
 for(const h of g){x=(x+h)%p; R.add(x);}return R;
}
function first(g,T) {for(let i=0;g.length;i++){
 if(g[0]>T)return [i,g[0]];
 g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));
 }return null;
}
let survivors=[], kills={}, tested=0;
for(let K=2;11*K+2<=770;K+=2)
 for(let C=2;C<3*K&&C+11*K<=770;C+=2){
  if(C%3===0||K%3!==C%3)continue;
  for(let c=11;C+c*K<=770;c++){
   if(c%3===0||(c-10)*K<=C)continue;
   tested++;
   const g=tape(C,K,c);
   const p=P.find(p=>residues(g,p).size===p);
   if(p){kills[p]=(kills[p]||0)+1;continue;}
   survivors.push([C,K,c,C+c*K]);
  }
 }
if(JSON.stringify(survivors)!=="[[10,40,19,770]]")throw Error(survivors);
const w=tape(10,40,19);
if(String(first(w,50))!=="8,160"||String(first(w.slice(8),210))!=="8,560")throw Error('first');
const counts=P.map(p=>p-residues(w,p).size);
if(String(counts)!=="1,1,4,1,2,2,5,3,6")throw Error(counts);
if(P.some(p=>residues(w,p).has((p-171266351%p)%p)))throw Error('CRT');

```
