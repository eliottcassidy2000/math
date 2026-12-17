# A sharp finite-lift obstruction behind determinant-zero period-pair transport

## What the original Lean uses

Source check against the [MIT verification index](https://math.mit.edu/~drew/alpoge-anon-claude/index.html), the pinned original import below, and [reading map #1056](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/bc5ebdd2c65e4e86b3cea4308d68acd955a9f4b6). This is an audit and independent local matrix calculation, not a Lean rebuild.

- [P.M67653:168–205](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-06/src/P/M67653.lean#L168-L205), `rel`: at a level N>1 the action on the primitive root supplies a unit s mod N. Matching the Fricke values gives an SL(2,Z) change, and the returned matrix is diag(s,1) times the reduction of the inverse change; its determinant is s. [Lines 207–231](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-06/src/P/M67653.lean#L207-L231), `conj`: a conjugate frame matches c₄,c₆, and the non-CM transport recovers a scalar integral endomorphism from scalar reductions at all levels. The sign in the coordinate comparison does not give a chosen integral lift by itself.
- [P.M61427:134–152](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-06/src/P/M61427.lean#L134-L152): the base witness asks for the action fixing the embedded number field. The independent `Dual` requirement preserves the determinant-zero witness and its isogeny degree condition and supplies a connecting matrix of determinant p.
- [P.M58036:207–240](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-06/src/P/M58036.lean#L207-L240), `v757872`: choose a kernel matrix B of determinant p with first row zero mod p and move the period pair. The new nilpotent is E21. For a field-fixing automorphism the source transports the intertwiner, forces its upper-right entry zero by primitive reduction, and uses the ratio of its two diagonal entries to normalize E21. The final lines transfer the separate squarefree degree condition by the adjugate and determinant divisibility. None of those final degree steps is replaced by this calculation.

The natural finite test beyond the mod-p normalized nilpotent is this: suppose exact Smith-form intertwining and a matching determinant are imposed at precision p^k. Which coefficients are determined, and can the remaining choices be made functorially for a whole matrix group? This is a local model stripped of analytic period comparisons; we do not assert that Lean asks for this section or supplies exact Smith-form intertwining at every prime-power level.

## Smith-form model and exact lost digits

Let R=Z/p^k and B=diag(p^s,1), with s≥1. Write
```
X=[[a,b],[c,d]],   Y=[[alpha,beta],[gamma,delta]],
B X = Y B,         det X = det Y in R.
```
Restrict to invertible X,Y. Put r=min(s,k). A source X is admissible exactly if c is divisible by p^r. Then a,d are units, and the equations force
```
beta=p^s b,  delta=d,  p^s gamma=c,  alpha=a.
```
The last equality is not an independent mark: equality of determinants gives d(alpha−a)=b(p^s gamma−c)=0. The unit d then cancels. All p^r possible gamma values are permitted; they agree modulo p^(k−r). Hence equal cyclotomic determinant removes the upper-left ambiguity but leaves exactly r undetermined digits in the lower-left coefficient. Modulo p^r, all the lifts preserve the line of E21 with the same normalizing character d/a. Reading that character cannot retrieve those digits. At full precision the upper-right term p^s b need not vanish.

## The lifts cannot generally be selected multiplicatively

The invertible pairs (X,Y) above form a group under componentwise product. Projection onto admissible X is onto with kernel Y=I+z E21, p^s z=0. This extension **splits if and only if k≤s**.

If k≤s, the source matrices are upper triangular and Y=diag(a,d) is a multiplicative section. If k>s, take X=I+p^s E21. Its order is p^(k−s). Every lift satisfies Y=I+gamma E21 with gamma≡1 mod p^(k−s), hence Y has order p^k. A group homomorphism lifting the identity cannot take an element of order p^(k−s) to one of order p^k. This rules out every section, not just a particular choice of digit representatives. For p=3,k=2,s=1, the source has order 3 and all three lifts, with gamma=1,4,7, have order 9.

For a finite replay, iterate over the two unit diagonal entries, every b, every multiple c of p^r, and the p^r solutions for gamma. Across (p,k)=(2,1),(2,2),(2,3),(2,4),(3,1),(3,2) and s=1,…,k+1 there are 95,036 matching pairs. Each is directly checked by the two matrix equations; the order obstruction is checked separately on its named source.

This gives a distinction useful for proposed absolute comparisons: full faithfulness at one digit, pointwise existence at higher precision, and an operation-preserving transport choice are separate. The arithmetic model exhibits the latter failure already at k=s+1. It does not contradict the original period-pair result, the earlier one-direction marked Fricke comparison, or a comparison carrying a genuine extra lift.
