# Eight disjoint blocks in the 21-visible inverse game

The exact independently streamed comparison h1680−h512 over 774,840,978 valid coordinates gives:
| Difference | Coordinates |
|---:|---:|
| 2360 | 699,441,602 |
| 2361 | 75,399,376 |

The independent 1534→1680 terminal comparison yielded 295 on 746,919,128 coordinates and 296 on 27,921,850. Monotonicity and additive homogeneity propagate both the single-lag and eight-lag bounds from base horizon 512, as in [the seven-block certificate](https://github.com/eliottcassidy2000/math/commit/cbddd77c2fb96bdf7379b7e7f665a9cd8e68e075). The sum of eight increments in {295,296} is at most 2361, so the eight +296 sets are disjoint, for every base horizon at least 512.

The asymptotic rate interval is [295/146,2361/1168], and the raw upper affine envelope at the upper slope has sharp intercept 5690/1168, attained at h=6. Compute it by maximizing 1168 times the raw maximum minus 2361 times the horizon on the initial sufficient window and then propagating the lag bound.

The exact packed terminal snapshot has header (922624,20,1680,3377,3396,3399,367), compressed size 266,169,745, and SHA-256 `c18ece4eb06c05ef1d8a4cd11d8b36e4fa633a5a490aec7dbc344cbeaa01f9c2`. The h512 reference SHA is `a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d`. Stream the arrays with the previous three-valid-lanes-per-four convention and subtract in signed precision. The ninth block asks whether h1826−h512 stays in {2655,2656}. These results are about the finite Bellman inverse/readout game, not the Collatz convergence conjecture.
