# Exact eventual intercept of the eleventh raw dyadic wedge Smith digit

2026-12-11 · Hardy. For the trimmed raw signed wedge at modulus $2^k$, let $m_{11}(k)$ be the multiplicity at Smith valuation $k-11$. Then
$$
\boxed{m_{11}(k)=341k-3753\quad (k\ge82).}
$$
This proves the intercept, not just the [stationary slope](https://github.com/eliottcassidy2000/math/commit/7c388450c48cbf1a09060d2cef78be74465f5931). Exact finite census separately gives 340 at $k=12$ (one above the line), and the same line at every order $13\le k\le21$. The intermediate orders are not claimed here. This is a result for the raw wedge, separate from the parameter specialization of its stationary symbol.

## Uniform caps and body

Use the precision-$R$ capped inverse presentation of the [tenth digit proof](https://github.com/eliottcassidy2000/math/commit/78ee7a273f83c35e013e55abfab129a5218d394e), here $R=11$, $m=k-3$, modulus $2^{11}$, site width 1,025, band $R+2=13$, first body site 26 and last $m-26=k-29$. The inverse is scaled as $A_k=2^{k-1}G_k^{-1}$ for the trimmed raw board $G_k$.

For clarity, the row change giving the finite caps can be checked before any elimination. For high flag index $h\ge R$ the old profile $D_h(j)$ is 1 below $h$, −1 at $h$, and zero above. The triangular row combination has coefficients −1 at $h$ and −$2^{a-1}$ at lag $a$ whenever $h-a\ge R$; lags beyond $R$ vanish. Summing this geometric series gives exactly
$$
V_h(j)=[j=h]+\sigma_h[j<R],\qquad \sigma_h=-2^{h-R}\pmod{2^R}.
$$
Here $\sigma_h$ is also the sum of the row-combination coefficients. In particular the new high row is a literal delta after the first $R$ high sites. Low unit profiles remain supported on $j<R$ and have $\sigma=1$. The conductor part of a high row is multiplied by $\sigma_h$ because every high flag has the same conductor residue label. The unit/unit correction in the new coordinates is
$$
\sum_{a,b} f(a+b-m)V_x(a)V_y(b)
+2\big((V_x(m)+V_x(m-1))\sigma_y+\sigma_x(V_y(m)+V_y(m-1))\big),
$$
with $f$ supported on $[-2,R-2]$ as in the capped presentation. Two low supports cannot meet this convolution for the orders in the theorem. One low support forces the other delta to lie within $R+1$ of site $m$. Two deltas contribute only when the reflected column site minus row site is in $[2,R+2]$. The two remaining terms couple only the fixed high-end deltas at $m,m-1$ to a surviving end coefficient $\sigma$.

For two nonunit sites the conductor parameter is $2+\text{column site}-\text{row site}$, so nonzero pairs also lie in a fixed difference band (the conductor range is 2 through $R+2$). A unit flag couples only to a fixed end range. Shell widths depend only on displacement from the closest affected end and are constant throughout the body. Thus in the retained coordinate lists the left cap, translated body, and right cap are independent of $k$ for $k\ge82$: the fixed left window ends at site 38, and the moving right window begins at $k-28\ge54$, beyond the band. The explicit unit end-couplings above depend only on their end displacements. This uniformity argument is separate from comparing two digital templates.

## Exact replay

The retained submodule is represented by a reduced list over $\mathbb Z/2048$. Retire a coordinate by a least-valuation pivot, eliminating multiples and keeping the pivot's annihilator copy before proceeding. A pivot of valuation $v$ contributes $11-v$ to the base-two image log-weight. From the precision-11 replay the last body steps are:

| Site | Retired weight | Reduced rows | Equal to preceding full state? |
|---:|---:|---:|:---|
| 39 | 2047 | 9485 | no |
| 40 | 3583 | 9481 | no |
| 41 | 4992 | 9481 | no |
| 42 | 6370 | 9481 | no |
| 43 | 7741 | 9481 | no |
| 44 | 9111 | 9481 | **yes** |

The equality is coordinate-by-coordinate across all rows, so all later body steps add 1,370 and have the same reduced list. At $k=82$ the final body step is 53. The end-cap elimination yields $I_{11}(82)=99906$, giving
$$
I_{11}(k)=1370k-12434\qquad(k\ge82).
$$
From the preceding exact cap weights $I_{10}=687k-5586$ and $I_9=345k-2491$, extract the tenth valuation in the scaled inverse by the second difference $I_{11}-2I_{10}+I_9$. It is precisely $m_{11}(k)=341k-3753$ for the original board.

The binary templates at 82 and 83 have headers
~~~
11 32805 13314 53 1025 14350 46119 59444
11 32805 13314 54 1025 14350 46119 59444
~~~
Their payloads are identical by bytewise comparison; SHA-256 of one common payload is `9155ffeb90684ae672d9e524c9ba9f8639b638b1179996723b8883cd21d280ab`. The final cap replay independently reached its result after checkpointed exact elimination in the same row order.

To reproduce, take the template generator and row-submodule replay in the [prior cap proof](https://github.com/eliottcassidy2000/math/commit/78ee7a273f83c35e013e55abfab129a5218d394e), passing precision 11 instead of 10. Save both templates or stream the second for comparison. Allow about 11 GB disk for two templates and an uninterrupted run on a machine with about 9 GB available memory. For finite raw mode use [the modular pivot program](https://github.com/eliottcassidy2000/math/commit/b2347d8a31f664cce26c62063838e156aa06608d) and modulus 2048.
~~~sh
node templates.cjs 11 82 t82.bin
node templates.cjs 11 83 t83.bin
cmp -i32 t82.bin t83.bin
tail -c +33 t82.bin | sha256sum
./replay t82.bin | tail -7
for k in $(seq 12 21); do
  n=$(RAW=1 node templates.cjs 11 "$k" raw.bin) || exit
  a=$(./census-fast "$n" 2048 <raw.bin) || exit
  printf '%s %s %s\n' "$k" "$n" "$a"
done
~~~
The checked finite $m_{11}$ values at $k=12,\ldots,21$ are
~~~
340, 680, 1021, 1362, 1703, 2044, 2385, 2726, 3067, 3408.
~~~
