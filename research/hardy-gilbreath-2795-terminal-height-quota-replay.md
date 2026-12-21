# The 168-layer plan certifies 2,795 capped Gilbreath terminal appends

The [2,894-column optimistic quota plan](./hardy-gilbreath-block-compressed-quota-ledger-2894.md) has now been evaluated with **the actual source tape**, not favorable independent Pascal windows. It certifies **2,795 arbitrary positive synthetic terminal half-gaps up to 8,192** on the fixed actual odd-prime ancestry through 80,420,113. This extends [the verified 2,780-gap anchor certificate](https://github.com/eliottcassidy2000/math/blob/af3bef77b0ddec9169d7f4f7e27e0a588c018d81/research/nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) by 15 columns. The final column is permanently binary at 4,690,016, or **2,503 rows before the old apex** at 4,692,519.

| Column | Permanent binary depth |
|---:|---:|
|1|16,498|
|256|121,598|
|1,024|824,047|
|2,048|2,677,427|
|2,500|3,830,703|
|2,650|4,255,245|
|2,700|4,403,092|
|2,750|4,553,806|
|2,780|4,644,635|
|2,790|4,674,870|
|2,795|4,690,016|

The original prime-2 wall still reads **zero** appended parities by the [same wall transfer](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md). The separate normalized apex at full width is 1 XOR the parities of gaps at offsets
```
1498, 1499, 1514, 1515, 1754, 1755, 1770, 1771, 2522, 2523, 2538, 2539, 2778, 2779, 2794, 2795
```
The 16 offsets follow from Lucas at depth 4,695,313; the original contribution 1 was independently computed by a second odd-only Eratosthenes sieve (4,692,519 old half-gaps, largest old half-gap 110). This is a width/read trade: the verified 2,780 width uses only eight gap reads. The nearby width 2,794 has 8 selected gap parities by the same rule; the constant term is not needed to compare the support sizes.

## Exact replay

Use the `source()` and `run()` functions in Neményi’s pinned C++17 replay. In `source()`, the existing check at offset 2,780 may be left intact as a fixture; change its local Lucas depth to `N+2794` to check the new normalized apex contribution instead. Keep the actual opposite-half pairing in the `Work` tree and the previous-word XOR in the exclusive prefix transform. Replace `main` by:
```cpp
int main(){
  auto v=source();
  const string counts="31114512111102242142042131401225021100331110121140023600031141351201122302022221302210100202211131210210011";
  vector<int> quotas;
  for(int i=0;i<(int)counts.size();++i) quotas.insert(quotas.end(),counts[i]-'0',i+1);
  assert(quotas.size()==168);
  assert(accumulate(quotas.begin(),quotas.end(),0)==8191);
  const auto z=run(v,quotas);
  assert(z.size()==2795 && z[255]==121598 && z[1023]==824047 &&
         z[2047]==2677427 && z[2779]==4644635 &&
         z[2789]==4674870 && z.back()==4690016);
  vector<int> active;
  constexpr int d=N+2794;
  for(int i=1;i<=2795;++i)if(((N+i-1)&d)==N+i-1)active.push_back(i);
  assert((active==vector<int>{1498,1499,1514,1515,1754,1755,1770,1771,2522,2523,2538,2539,2778,2779,2794,2795}));
  cout<<z.size()<<" "<<z.back()<<endl;
}
```
The observed replay output was `2795 4690016`. Failure of the next column by the old deadline in this ledger means only the specific restart certificate ran out of room. The appended values are synthetic, not asserted consecutive prime gaps. This proves neither a uniform gap bound nor the infinite Gilbreath conjecture.
