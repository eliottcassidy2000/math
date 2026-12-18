# The complete power-pin curve for cyclic Steiner packings at 31

The [unrestricted maximum and six-pin maximum](./tournament-31-cyclic-steiner-maxima-census-and-power-pins.md) are 23 and 11. The exact curve for intermediate pins is below. The six power sheets come in three *signature pairs*, indexed 0,1,2, with type IDs 55,52,48 in the [exact replay](./tournament-31-cyclic-steiner-maximum-23-replay.cpp). Pins are counts of actual named sheets in each of those pairs, not a count of available distance resources.

Up to cyclic rotation of the three slots the table is:

| Pins | Max total sheets |
|---|---:|
| 000 | 23 |
| 001 | 23 |
| 002 | 22 |
| 011 | 23 |
| 012 | 21 |
| 021 | 22 |
| 022 | 19 |
| 111 | 23 |
| 112 | 19 |
| 122 | 15 |
| 222 | 11 |

Multiplication of the translation labels by 3 cycles the three signatures (following the exponents in the field chart). Repeating it leaves the optimization invariant. The patterns 012 and 021 are not cyclic rotations, and their capacities genuinely differ by one. In particular one representative per signature pair is compatible with a maximum bank, but every four-pin set forces the maximum down to 19, not merely to 22.

## Exact replay modification

Use the complete integer resource search in the linked replay; only replace the final two assertions and output after setting U u by the following loop. Each pin consumes one use of each of the five signatures of its type. Because each signature has two actual translation orbits, fixing which copy a pin occupies is harmless: any subsequent use can take the unused copy, and the three power signatures have disjoint resources. The exhaustive search begins at the unrestricted maximum and descends to the first feasible count.

```cpp
for(int a=0;a<=2;a++)for(int b=0;b<=2;b++)for(int c=0;c<=2;c++){
  U live=u,dbl=u;
  int counts[3]={a,b,c},pins[3]={55,52,48};
  for(int i=0;i<3;i++)for(int j=0;j<counts[i];j++){
    U w=t[pins[i]];
    assert((live&w)==w);
    live&=~(w&~dbl);
    dbl&=~w;
  }
  int init=a+b+c;
  for(int r=23-init;r>=0;r--)
    if(solve(live,dbl,r)){cout<<a<<b<<c<<" "<<r+init<<"\n";break;}
}
```

This is a statement on the named cyclic chart. It gives a concrete example where a pin's type and cyclic position, not merely the number of pins, controls global capacity.
