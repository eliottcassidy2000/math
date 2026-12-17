# Third fresh Collatz raw-square join excluded through 82 inverses on the fixed ascent

For the genuine (32,32) pair, on every rung k≥7 and every landing on its initial repeated-110 ascent, a third fresh raw-square join from below is excluded through **82 inverse steps**. The pair itself survives. This adds length 82 at landing 4 to the [length-81 whole-ascent certificate](https://github.com/eliottcassidy2000/math/blob/89c11686952d373d2fa06f77e843da43dfcf117c/research/heraclitus_collatz_third_square_join_exclusion_81_whole_initial_ascent.md). [Landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [the later landings](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) already reach 86. No table seam or primality of the starting integer is assumed. This is bounded in inverse length, not in starting seed size, and does not prove global descent.

## Exact ledger

At landing 4 and width 82, the filter emits **251,535** distinct tapes. The final linked test is needed for **447**; **zero** remain unresolved. The largest prime that vetoes a tape at that final stage is 13121. Independent reading of the sorted TSV reconstructs each affine coefficient and checks its odd-inverse congruences and terminal slope. The counts at odd lengths h=53,…,61 are 148141 / 62785 / 23753 / 11884 / 3921 / 824 / 192 / 33 / 2.

    532c4e09e2ab0650466e9b90d5b4baee675ec96902d417d09affff42bd054039  sharded-82.tsv
    2b97b921eab79c8f3c8d5b5534cdb297c0485d6e48c587a9f0a39e429d60d2e6  parallel-veto82.json

In order, the eight verifier chunks have 31505 / 31475 / 31410 / 31399 / 31526 / 31473 / 31428 / 31319 tapes; their respective full linked counts are 56 / 52 / 60 / 57 / 64 / 63 / 53 / 42. Every open list is empty. The aggregate uses recursively sorted keys, compact comma/colon separators, and no final newline.

## Complete replay

Use the length-81 C++ from the [preceding certificate](https://github.com/eliottcassidy2000/math/blob/89c11686952d373d2fa06f77e843da43dfcf117c/research/heraclitus_collatz_third_square_join_exclusion_81_whole_initial_ascent.md) (apply its own short patch first), and the [pinned linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). For the full per-chunk JSON in the proof, the original verifier's final assertion may remain; it succeeds. Apply the exact C++ change below.

```python
from pathlib import Path
a=Path("shard81.cpp").read_text().replace("[82]","[83]").replace("h<L;++h)norm3","h<L&&h<81;++h)norm3")
a=a.replace("for(int h=0;h<L;++h){mm[h]=P3[min(h,g+22)];inv3[h]=inv(P3[h],M);}",
            "for(int h=0;h<L;++h)mm[h]=P3[min(h,g+22)];\n  for(int h=0;h<L&&h<81;++h)inv3[h]=inv(P3[h],M);")
a=a.replace("cut[l][h]=((A*P2[L]-1)/D>=P3[h+L-l]);",
            "cut[l][h]=(h+L-l<81&&((A*P2[L]-1)/D>=P3[h+L-l]));")
a=a.replace("below[l][h]=((A*P2[l])/D<P3[h]);",
            "below[l][h]=(h>=81||((A*P2[l])/D<P3[h]));")
Path("shard82.cpp").write_text(a)
```

Save the following as `frontier82.py`. It covers every compatible prefix, splitting only selected heavy subtrees, and produces 328 disjoint shards.

```python
A,D,d=27,16,7;K=3**25
B=((32*3**20+92064214136)*pow(14755320499,-1,K))%K
v=B*pow(D,-1,K)
hot={'0011100011111110','0011101011111100','0011101011111110'}
heavy={'0011100011111110000110110110','0011101011111110001011011011'}
t=[('0',0,-14)]; out=[]
for i in range(2,38):
 q=[]
 for w,h,c in t:
  for bit,hh,cc in [(0,h,2*c),(1,h+1,2*c-3**h)]:
   if bit and hh<=25 and (cc+A*2**i*v)%3**hh:continue
   q.append((w+str(bit),hh,cc))
 if i==16:
  assert len(q)==138 and max(h for _,h,_ in q)==11
  out.extend(w for w,_,_ in q if w not in hot)
  q=[x for x in q if x[0] in hot]
 if i==28:
  out.extend(w for w,_,_ in q if w not in heavy)
  q=[x for x in q if x[0] in heavy]
 t=q
out.extend(w for w,_,_ in t)
assert len(out)==len(set(out))
print("\n".join(sorted(out)))
```

```sh
set -e
g++ -O3 -std=c++17 shard82.cpp -o shard82
python3 frontier82.py > words
test "$(wc -l < words)" -eq 328
mkdir -p shards linked82
while read -r w; do ./shard82 82 82 "$w" > "shards/$w.tsv"; done < words
while read -r w; do cat "shards/$w.tsv"; done < words > sharded-82.tsv
sha256sum sharded-82.tsv
split -n l/8 --numeric-suffixes=0 sharded-82.tsv linked82/in
for f in linked82/in??; do node veto.cjs "$f" > "$f.json"; done
```

Several long shards in the actual run resumed after their final complete newline-terminated tape. At partial depth l, discard a subtree only if its prefix is smaller than the leading l bits of the checkpoint word. At depth 82 discard the checkpoint itself. The completed TSV prefixes and suffixes were checked for strict order and agreement with their shard prefix before concatenation. The unresumed commands above reproduce the same final ordered rows; they do not reproduce intermediate counters.

### Integer safety and the next scan

Every compatible length-16 prefix has at most 11 odd inverses, so at width 82 we may bound h≤77 in all signed coefficient computations. For the coefficients in this replay, 27(2^82+3^77)<2^127; putting the odd increments as early as possible gives the offset magnitude bound 14·2^81+16(3^77−2^77)+7·3^77<2^127. The height-comparison table never needs to materialize 3^81: it is already larger than 27·2^82/16. The modular table still needs a value at every h<82, which is why its exponent is capped independently of that height table.

The same prefix recurrence also gives 2,397 compatible prefixes at depth 26, at most 16 odds, and 56,990 at depth 37, at most 22 odds. At depth 37 max |c| is 2,335,458,556,188. Bounding the remaining 55 moves all by odd moves gives final h≤77 and offset bound 2^55·2335458556188+(3^55−2^55)·3^22+7·3^77<2^127. Together with 27(2^92+3^77)<2^127, this makes the signed coefficient arithmetic safe through width 92 with the same overflow-aware table logic and resized arrays. **This is not an exclusion beyond 82**; the leaf bank at those widths still has to be run.
