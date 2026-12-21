# A mod-four lower chart and linked 3–5–7 wheel certify 8192 gaps with zero extra raw anchor

The previous [one-cap-bit certificate](gilbreath-two-shore-pair-consistency-single-cap-bit.md) used cap 36, situated mod-8 chart through row 64 and a single inequality for the third half-gap. The [prefix-shift obstruction](gilbreath-prefix-shift-exact-no-cap-bit-obstruction.md) proves that even the entire mod-8 chart alone does not determine the early wall for arbitrary integer tapes. Here we combine the local pair tensor with a genuinely arithmetic endpoint wheel and **halve the residue modulus while removing the raw gap anchor**.

## Exact finite statement
Take the first 8192 half-gaps of consecutive odd primes starting at 3. Supply only:
1. starting position 3;
2. positive raw half-gaps bounded by 36;
3. their situated absolute-difference lower chart modulo **4** through row 64;
4. every successive endpoint passes the 3–5–7 wheel (with equality to one of the wheel primes permitted).

Every compatible bounded integer tape, even one allowed to skip primes, gives an original leading Gilbreath wall of ones for this entire 8192-gap segment. No exact raw gap magnitude, prime-position anchor, or independently supplied comparison sign is used. The wheel need only be applied to the first 16 endpoints for this proof.

## 1. Exact linked prefix transfer, not independent wheel marginals
As each raw gap x is appended, track the *same* integer endpoint P and entire exact right-edge difference diagonal D. Update P→P+2x and form the new diagonal by successive abs(x−D_i), using the preceding output as the next input. Reject if any new diagonal value disagrees with its supplied lower chart residue or if the new endpoint has a forbidden 3,5,7 divisor. At the first 16 gaps the supplied chart includes the entire difference cone, so this enumerates all compatible prefixes exactly. Identical states (P,D) can be merged; count histories when merging, so uniqueness of states alone is not mistaken for uniqueness of tapes.

With modulus 4, cap 36, and the linked wheel, the exact prefix state counts at lengths 1..16 are
```
6,25,40,56,75,114,188,219,92,176,162,283,269,337,3,1.
```
The corresponding history counts are
```
6,25,40,57,76,119,195,222,96,182,166,289,275,343,3,1.
```
At length 16 there is one history, namely
```
1,1,2,1,2,1,2,3,1,3,2,1,2,3,3,1.
```
In particular all compatible tapes have the true first 16 raw gaps and the true early wall. This is a finite recoverability statement derived from the specified coarse data, not an extra supply of those raw values.

For comparison the mod-8 prefix chart with the same cap needs only one wheel prime 5 (or 7) and 29 gap positions to force the original third cap; using 3,5,7 needs 13 positions. If only the first three lower rows of the mod-8 prefix chart are supplied, the full 3–5–7 wheel still forces the third cap by position 30, even though the state need not be unique. These are separate tradeoffs between modulus, chart depth and wheel budget.

## 2. All later wall cells by joint pair propagation
Use the same exact pair-domain consistency as in the one-cap-bit note: keep all allowed adjacent integer pairs (≤36 and matching each residue), intersect their shared-middle supports, and at each diamond retain only triples (a,b,c) for which the two parent pair states and the child pair (|a−b|,|b−c|) all occur. Propagate bidirectionally to a fixed point. Top gaps are positive; later values may be zero. Every compatible true tape is preserved because each of its shared integer triples witnesses every retained pair.

At modulus 4, cap 36, depth 64:
* Without any raw anchor, the exact pair filter already certifies the entire row 64 binary. It leaves 14 wall cells uncertified.
* If only the third gap is restricted to the derived cap x<6 (its residue 2 then means x=2), the pair filter certifies all but six wall positions. Precisely the remaining upper endpoints are row indices (8,9,10,11,12,13) with bounds (28,28,28,28,12,4). The full row 64 remains certified binary.
* The exact prefix wheel from §1 forces the first 16 raw gaps, hence every one of these six early wall values is the actual ≤1. Thus combining the two certificates eliminates all wall failures without providing any raw anchor.

For p_2's leading 1, an adjacent half-gap entry 0 or 1 means its doubled value is 0 or 2 and the new leading value remains 1. After row 64 all half-gap entries are binary under every compatible lift, so every later difference remains binary. This proves the stated entire finite wall.

The pair closure uses bitsets of at most 10 possible values per coordinate (one row bitmask for each first coordinate value), with a queue revisiting local constraints when a pair changes. Unanchored run: 1,831,325 pair visits and 2,586,516 reductions. The third-cap-derived run: 1,831,433 pair visits and 2,586,683 reductions. No exact magnitude observations other than the derived finite prefix are used.

## 3. Reproducible prefix verifier
```
states = {(P=3,D=empty,history=empty): weight 1}
for j in 0..15:
    new = empty dictionary
    for state in states:
        for x in 1..36 with x≡given row0[j] mod4:
            P' = P+2x
            reject if q divides P' and P'!=q for any q∈{3,5,7}
            d=[x]; v=x
            for i in 0..j−1:
                v=abs(v−D[i]); d.append(v)
                reject if v mod4 != given row(i+1)[j−i−1]
            add state (P',d), summing history weights
    states = new
assert total history weight after j=15 is 1
```
The pair verifier is identical to [our preceding exact pair algorithm](gilbreath-two-shore-pair-consistency-single-cap-bit.md), except modulus 4 and the above derived restriction. This is a finite exact replay, not an assumption that individual wheel survivors are independent.

## Transfer and the next boundary
The two incomplete techniques are combined into one proof: the arithmetic wheel resolves the first-hit translation mode in the prefix, and the pair tensor resolves its propagation through the later reset. Neither one alone proves the finite bound at modulus 4. In tournament language the three wheel coordinates must all read the same marked endpoint and diagonal; in Ferrers/Zeckendorf language the early cap is a local carry and the late binary row is a reset boundary. The common comparison object preserves the same integer tape throughout the two tests, not merely each local marginal.

The remaining infinite target is to obtain a uniform actual prime cap/chart renewal or a translated-prefix certificate that remains valid indefinitely. The supplied finite chart and cap are still substantive inputs. This theorem does not prove Gilbreath.
