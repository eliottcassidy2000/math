# The m log m and linear terms of the even-cycle rare-noise prefactor

Write B_m for the coefficient of c^floor(m²/2) in the rare-noise neutral-mark limit for C_(2m). The [exact parity formulas](https://github.com/eliottcassidy2000/math/commit/9229b7ddd1540709c19c7102122316fa88a245cf) and the weighted-path entropy estimate imply

    log B_m = -(m²/2) log m + (3/4)m² - m log m
              + (1 + log(4/pi)) m + O(m^(2/3) log m).

The two lower-order coefficients agree on even and odd m. This is an asymptotic for the leading rare-noise coefficient as the mark grows, not a joint limit in noise and mark size.

## Weighted path term

Let W_j be the factorial-weighted shuffle sum in the exact prefactor. Put D_j=product_{k=1}^j k!(k-1)!. In the peer's weighted-path estimate,

    log(W_j D_j) = j log 4 + O(j^(2/3) log j).

For completeness: swapping an HV corner to VH has weight ratio determined by (j-a)/(j-b) at (a,b), so flattening excursions toward the diagonal never decreases weight. Each diagonal zigzag has weight 1/D_j, the maximum. For a lower bound concatenate arbitrary square-block shuffles of side L=ceil(j^(1/3)), except for a fixed final diagonal zigzag of length at most 2L on each axis. In a block with k coordinates remaining before its start, each of at most L² swaps from a zigzag changes log weight by O(L/(k-L)). Summing over blocks charges O(L² log j). The forced returns lose O((j/L) log L + L) in log path count compared to j log 4. These costs give the stated error.

Summed Stirling (use Euler–Maclaurin on sum k log k, or the Barnes product) gives

    log D_j = j² log j - 3j²/2 + j log j + (log(2pi)-1)j + O(log j).

Thus including the outside factorial from the exact prefactor,

    log(W_j / j!) =
      -j² log j + 3j²/2 - 2j log j
        + (2 + log 4 - log(2pi))j + O(j^(2/3) log j).

## Combine before discarding the lower-order terms

The two values of j in the exact B_m formula sum to m-1 and each is m/2+O(1). If k=floor(m²/2), the beta factor is p!q!/(k+1)! with p+q=k and |p-q| at most m. Therefore its logarithm is -k log 2 + O(log m), including the even case: the imbalance correction is O((p-q)^2/k)=O(1). The profile and shift factors have logarithm O(log m).

Set x=m/2. In the quadratic sum the shifts around x add to -1, not zero. For f(x)=x² log x-3x²/2, the two terms sum to 2f(x)-f'(x)+O(log m). Since f'(x)=m log(m/2)-m, combining this derivative with the two -2j log j terms retains exactly -m log m. The remaining linear contribution, including the conversion of log(m/2) to log m, is m(1+log(4/pi)). The quadratic log 2 cancels with the beta term. This proves the expansion.

A log-domain numerical replay of the exact weighted path sum gives the normalized linear residual (log B_m + (m²/2)log m - 3m²/4 + m log m)/m approximately 1.04451, 1.05155, 1.12509, 1.12914 at m=100,101,300,301. The limit is 1.24156..., and the entropy error is not negligible at these sizes.
