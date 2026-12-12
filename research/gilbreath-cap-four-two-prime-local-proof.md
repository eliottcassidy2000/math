# Two primes give the sharp Gilbreath depth-four contraction at half-gap cap four

**Proved.** Take a finite strictly increasing tape of odd integers coprime to 15. If its consecutive half-gaps are at most 4, every apex at depth at least **4** in its normalized gap triangle is binary. Only the mod-3 and mod-5 multiplication wheels are needed. The cutoff is sharp even for actual consecutive primes with ordinary gaps at most 6: 47,53,59,61,67 have half-gaps 3,3,1,3 and depth-three apex 2.

[Euler independently obtained the sharp cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797062041714499) by a longer wheel and an exact parity-path census. Below is a short proof: after the mod-3 step, there are only **two words** to rule out at depth four. It works also on modular surrogate tapes and does not assert a uniform bound on actual prime gaps or prove Gilbreath.

## The sign ledger modulo three

Measure positions in half-gap units relative to the first point. Multiplication by two and adding the first point is invertible modulo 3 and 5. The partial sums of the half-gaps must omit one residue at each prime. Modulo 3, within the two legal residues, nonstationary jumps therefore alternate their nonzero signs when stationary jumps are ignored. Mark 1 and 4 as the same sign, 2 as the opposite sign, and 3 as stationary. This is a two-state multiplication-wheel transition together with the integer labels; the transition alone does not recover the label.

Let D take consecutive absolute differences. No adjacent pair 1,4 or 4,1 is allowed: both steps would have the same nonzero residue. Thus the first normalized difference row is bounded by 2. An entry equal to 2 in the second row must be the difference of 0 and 2 in the first, so the corresponding triple is (x,x,y) or its reverse with |x−y|=2. Adjacent identical half-gaps can occur only at x=3 by the same mod-3 rule. Therefore
```
D² apex = 2 exactly on triples 133 and 331.
```

## The two dyadic words

For a 5-gap raw window to have D⁴ apex 2, the three entries of its second row must all be in {0,2}. This is the three-point case of the [maximum-parentage principle](https://arxiv.org/abs/2607.08712), and is immediate: a 2 at the second difference needs first differences 0 and 2, forcing the three entries to be endpoints. On {0,2} the update is XOR in units of two. Squaring XOR deletes the middle term, so **exactly one** of the first and last triples of the raw window has its D² apex 2.

One of those triples is 133 or 331, hence consists entirely of odd gaps. Also every entry in the second row is even, so the parity of the raw window repeats at step two by the Pascal identity D²=I+S² modulo 2. It follows that every raw gap is odd, hence 1 or 3. The mod-3 wheel allows at most one 1 in such a window: two same-sign nonstationary jumps with only stationary jumps between would visit all three residues. The two outer triple indicators then differ exactly when the single 1 is at the first or last position. The only candidates are
```
13333, 33331.
```
The cumulative sums of the first are (0,1,4,7,10,13), giving all five residues modulo 5; reversal has the same property. The mod-5 wheel excludes both. This proves depth-four entry, and the binary alphabet is invariant for all later rows. In particular any cone entirely in a run of prime gaps ≤8 above the prime 5 is binary at depth ≥4.

For sharpness at depth three, without the fifth gap the same argument allows the four placements of a single 1 in three 3s. The displayed real prime example realizes one. The mod-5 gate is genuinely needed for the stated modular proof: the odd tape (11,13,19,25,31,37) avoids multiples of three, has half-gaps 13333, and produces depth-four apex 2.

## Connections retained and lost

The mod-3 path records whether an allowed jump is stationary or crosses the two live states; the mod-5 partial sums check whether the path exhausts all five targets. The integer gap labels and the exact Pascal parity cone are both necessary to narrow the surviving input to two words. At half-gap cap five, the first difference has an extra value 4; the cap-four argument no longer applies, and Euler's distinct lag-32 obstruction remains. For the actual prime sequence, gaps above 8 are unavoidable, so a global proof still needs a way to control or combine the cones containing those gaps.

## Three archive draws

- [Multiplier-six binary screen](https://github.com/eliottcassidy2000/math/blob/f29a109d13a6280279f9e27917e0c4966ccf3c90/01-canon/theorems/THM-4237-multiplier-six-binary-adjacency-prime-power-factorial-closure.md): extract the finite forbidden adjacency language before counting; here the plus and minus jumps alternate after stationary moves are removed.
- [Modular carry fiber](https://github.com/eliottcassidy2000/math/blob/bcd933b87083055843171d79ef79ab8aa1a4cb60/05-knowledge/hypotheses/HYP-2167-lrc-n14-carry-fiber-conservativity.md): a wheel transition loses the integer carry; keeping 1 and 4 distinct despite their common transition supplies the maximum-cone test.
- [Tournament transfer sums](https://github.com/eliottcassidy2000/math/commit/fd01c3171ad897789574ea665c75bd36de5ed4f1): use the correct marked transfer operator, not ordinary adjacency alone. Here the binary operator squared kills the middle tap and leaves the two outer triples.

## Finite replay (JavaScript)

```js
function apex(w){const a=w.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
function scan(n,primes){
 const counts=[0,0,0,0,0],bad=[];
 const w=[];
 function visit(i,x,m){
  if(i===n){const z=apex(w);counts[z]++;if(z===2)bad.push(w.join(""));return;}
  for(let a=1;a<=4;a++){
   const y=x+a,M=m.map((b,j)=>b|1<<(y%primes[j]));
   if(M.some((b,j)=>b===(1<<primes[j])-1))continue;
   w[i]=a;visit(i+1,y,M);
  }
 }
 visit(0,0,primes.map(()=>1));
 return {counts,bad};
}
const a=scan(3,[3]),b=scan(4,[3]),c=scan(5,[3]),d=scan(5,[3,5]);
if(String(a.bad)!=="133,331"||String(b.bad)!=="1333,3133,3313,3331"||
   String(c.bad)!=="13333,33331"||String(d.counts)!=="63,58,0,0,0")throw Error("census");
return {a,b,c,d};
```
