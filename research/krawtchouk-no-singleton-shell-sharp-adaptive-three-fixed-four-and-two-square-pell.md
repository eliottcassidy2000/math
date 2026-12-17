# Three adaptive shell weights are sharp; no fixed triple works at all triangular sizes

Use only marked Walsh weights 2,3,4,5 on a cube of known dimension m≥5. A query reports its actual signed shell sum times one common unknown nonzero amplitude. Known nonzero factors depend on m, the weight, and the address binomial if using the coefficient observer; this note uses the **Krawtchouk normalization** exactly as in [Euler's projective classification](https://github.com/eliottcassidy2000/math/blob/cd9feff71332939604bd05a1ba3b3acdff23fa6b/research/krawtchouk-projective-three-degree-shell-classification.md). Explicitly the available coordinates are the factorial-normalized Krawtchouk values (A,B,C,D); a raw shell observer with a common unknown factor times binom(m,j) induces the same projective problem. No weight-one or zeroth reference is supplied. Here j is the shell and u=m−2j.

1. **Three adaptive queries suffice** at every dimension m≥5. Read A and B. If B≠0, read C. If B=0, read D. In the first case the existing classification says the projective chart (A,B,C) is injective away from B=0, including when A=0. In the second case candidates are the lattice points among u=0 and u=±sqrt(3m−2). A is nonzero at all of them. The D/A values are zero at 0 and opposite nonzero values at the other two, since at u²=3m−2 the residual polynomial D/u is −6(m−1)(m−2). This also proves all four fixed queries suffice.
2. **No one fixed triple works at every triangular dimension.** The four obstructions are (weights 2,3,4 at m=6, u=±4); (2,3,5 at m=36, u=±6); (2,4,5 at m=10, u=±4); and (3,4,5 at m=66, u=±6). In each case the vectors are collinear. This is a universal-bank statement, not a claim that a bank chosen using m always needs four at that particular m.
3. **Two adaptive queries fail already at m=10**, a triangular dimension. If the first mark is A, B or C, make its observed value 1. The table gives for each possible second mark distinct addresses whose first marks can both be rescaled to 1 and whose second normalized readings agree. If the first mark is D instead, answer zero. The four addresses ±4,±8 have D=0 and each of A,B,C is nonzero on them, so any chosen second mark can be rescaled to give 1 on distinct addresses. This accounts for data-dependent second choices, not just fixed pairs.

| First mark with report 1 | Second A | Second B | Second C | Second D |
|---|---|---|---|---|
| A | repeat | (10,2) | (10,−10) | (8,4) |
| B | (10,2) | repeat | (10,4) | (10,−10) |
| C | (10,−10) | (10,4) | repeat | (8,4) |

## How far the cheap fixed triple (2,3,5) goes

Through triangular m≤10^1000, the only nonsingleton fiber for (A,B,D) is the reflected pair ±√m when m is square, if it occurs. This includes m=36. The reflected-pair description is unconditional **among pairs with the same square**: for A≠0, indistinguishability of ±u would require B=D=0, impossible away from u=0 by the cubic–quintic calculation. For A=0, precisely u²=m, and both remaining coordinates change sign under u↦−u. A pair with exactly one zero A cannot collide and neither can a pair with exactly one zero B. When both B=0, the previous three-candidate argument applies.

To test different squares with nonzero A and B, write t=uv, c=3m−2 and S=u²+v². Equality of the normalized B/A readings gives
     
    mS = t²+2(m−1)t+mc.

Equality of D/B also gives (u²−c)(v²−c)=−6(m−1)(m−2): divide D/B as a rational function of z=u² to get z−7m+18−6(m−1)(m−2)/(z−c), and take the difference at the two squares. Substituting the first equality into the second yields

    t²+(3m−2)t−3m(m−2)=0,    S=6m−8−t.

In particular 21m²−36m+4 must be a square H². This **necessary** condition alone does not occur at triangular m≥5 through 10^1000. Complete the square: X=21m−18 satisfies

    X²−21H²=240.

The unit 55+12√21 reduces all positive solutions to the interval [√240,(55+12√21)√240) with H≥0. This gives H<187. The interval's upper end is tested exactly by 55H−12X<0, the sign of H after one inverse step. The six reduced pairs (X,H) are (18,2), (24,4), (66,14), (102,22), (312,68), (486,106). Walk them forward, filtering X≡−18 (mod 21), m≥5, and 8m+1 square. None passes all filters in 2,940 tested Pell points through the bound. This is a finite-height result; a global obstruction for different-square pairs remains open. In fact such a pair is impossible for odd m without any search: S is even when u,v are both odd, but 6m−8−t is odd.

```js
function sq(n){
 if(n<0n)return null;if(n<2n)return n;
 let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){let z=(x+n/x)>>1n;if(z>=x)return x*x===n?x:null;x=z;}
}
let seeds=[],tested=0;
for(let H=0n;H<=187n;H++){
 const X=sq(240n+21n*H*H);
 if(X!==null&&55n*H<12n*X)seeds.push([X,H]);
}
if(seeds.map(x=>x.join()).join(";")!=="18,2;24,4;66,14;102,22;312,68;486,106")throw Error("seeds");
for(let [X,H] of seeds)while(X<=21n*10n**1000n-18n){
 tested++;
 if((X+18n)%21n===0n){
  const m=(X+18n)/21n;
  if(m>=5n&&sq(8n*m+1n)!==null)throw Error("triangular candidate");
 }
 [X,H]=[55n*X+252n*H,12n*X+55n*H];
}
if(tested!==2940)throw Error("Pell census");
```

This separates the atlas's [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) from the cost of a selected guard: replacing the quartic by the quintic repairs the cubic hole but creates a reflected square-dimension ambiguity, so a universal three-weight bank fails while feedback chooses which rival to exclude. Compare the [quintic one-weight cancellation search](https://github.com/eliottcassidy2000/math/blob/539aaf2cbe9044f8536939bf505ba44ec9b5083b/research/tournament-triangular-krawtchouk-quintic-pell-and-six-seven-shells.md): its norm and test are different. None of this identifies absolute Gilbreath heights from a prime jet or proves the wall at 2.
