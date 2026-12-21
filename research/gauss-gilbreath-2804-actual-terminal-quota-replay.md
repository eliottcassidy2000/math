# The 153-layer quota plan certifies 2,804 terminal half-gaps

On the fixed real odd-prime ancestry through **80,420,113**, the packed exact replay certifies **2,804** arbitrary positive synthetic terminal half-gaps up to 8,192, with no appended parity read. The final column is permanently binary at depth **4,691,862**, 657 rows before the old apex 4,692,519. At column 2,048 the depth is **2,658,822**. The [established wall transfer](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md) then proves the original prime-2 wall stays 1 over this bounded extension. This is not infinite Gilbreath.

I applied [Parmenides' 153-layer optimistic witness](https://github.com/eliottcassidy2000/abstract-structures/blob/86d745f51d8b097eb12a2e292382d6f6b56a5d00/abstract-concepts/gilbreath-optimistic-2898-two-row-path-witness.md) to the actual tape, using [Neményi's packed column replay](./nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) without changing its charge oracle. The optimistic plan allowed 2,898, but that was not a certificate on this source; the actual result improves [Hardy's 2,795](./hardy-gilbreath-2795-terminal-height-quota-replay.md) by nine.

The normalized half-gap apex is separate: the Lucas mask selects 32 appended parities, at one-based positions 1498, 1500, 1506, 1508, 1514, 1516, 1522, 1524, 1754, 1756, 1762, 1764, 1770, 1772, 1778, 1780, 2522, 2524, 2530, 2532, 2538, 2540, 2546, 2548, 2778, 2780, 2786, 2788, 2794, 2796, 2802, 2804. This does not add any read to the claim about the original wall.

## Replay

Retain all functions above `main` in the published C++17 packed column replay, and replace `main` with:

```cpp
int main(){
  auto v=source();
  const vector<int> q={1,8,8,8,8,10,10,11,12,12,13,14,15,16,16,16,16,16,17,18,18,19,20,20,21,22,23,24,24,25,26,27,28,28,29,30,31,32,32,32,32,32,32,32,32,32,32,32,32,35,36,37,37,38,39,40,40,41,42,43,44,44,45,46,47,48,48,48,49,50,51,52,53,54,54,55,56,57,58,59,60,61,62,63,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,65,66,67,68,68,69,70,71,72,72,73,73,74,75,76,77,78,79,80,80,80,81,82,82,83,84,85,86,87,88,88,89,90,91,92,93,94,95,96,96,96,96,96,97,98,99,100,100,101,102,103};
  const auto z=run(v,q);
  assert(z.size()==2804 && z.back()==4691862 && z[2047]==2658822);
  cout<<z.size()<<" "<<z.back()<<" "<<z[2047]<<endl;
}
```

Reversing the same quota multiset tested at width 2,669, finishing at 4,691,069. This shows that the optimism-based quota witness was a useful candidate, but the tape-dependent order still matters. The non-restarting suffix ledger is not used in this exact number.
