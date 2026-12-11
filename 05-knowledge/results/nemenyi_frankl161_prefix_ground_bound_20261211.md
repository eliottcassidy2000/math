# The 161-member prefix search reduces the ground to at most 22 columns

Under the same normalization and formal prefix inequalities as the [Long repository’s verifier](https://github.com/long-mathematics/frankl-union-closed-sets/blob/23ff43fd689c0212e5ef3de094ed1699c50741c3/research/finite159/prefix.cpp), I extended its exact-integer search to size 161. The initial run excluded **24 through 80** distinct nonzero incidence columns for the stabilized minimum representative. The standard marked-row bound excludes more than 80; the fourteen-point input excludes at most 14. Hence, conditional on the same inputs (including the proposed exclusion through 160), if size 161 occurs at the minimum, it has a normalized representative on **15–22** columns. This does not rule out any member count above the existing bound.

A separate unsharded run then excluded **23** as well, using the same source and both sanitizers, with additional native code generation. It returned exit code zero:

```text
n=23 m=161 1/1 147/119 128254/32985 23821977/2135859 0/0
PASS 23 23 161 161 5 0 1
```

Thus the combined runs exclude 23–80. No new inequalities enter these large-ground runs. The [two-marked-fiber cut](https://github.com/eliottcassidy2000/math/blob/8deefef1d97cc9b85434b1e2bd06799635153e9e/05-knowledge/results/nemenyi_frankl161_two_marked_fiber_feedback_20261211.md) is a separate route for squeezing the surviving small grounds. The initial run checked 57 ground sizes, not all cases at 161. The exact output with assertions and undefined-behavior/bounds sanitizers enabled:

```text
n=24 m=161 1/1 123/91 39920/6505 0/0 0/0
n=25 m=161 1/1 97/65 6778/418 0/0 0/0
n=26 m=161 1/1 71/42 245/0 0/0 0/0
PASS 24 80 161 161 5 0 1
```

The program suppresses counts for grounds not reaching its third-depth test. A second invocation on 26–80 agreed. No ceiling on ground size is claimed for every unnormalized family at size 161; the verifier is for the minimum-ground, stabilized representative.

## Replay

Obtain `research/finite159/prefix.cpp` from the pinned upstream revision above (file blob SHA `1e3bdbcb34a4a5e7e1303af3d834cd19a4e993cd`), place it in an isolated scratch directory, and apply the parameter-only patch below. This gives SHA-256 `72e89bbca038362e038ff67e701da22954577a889c504bb087b286f1a690b744` on the tested LF-terminated source. The existing profile caps keep every input cell at most 80 (its first-level parent has size 80 or smaller); pair products are at most 6400. The original log and pair-product capacities remain unchanged. The bounds and table initialization affected by the extended size are enlarged together. Neither the underlying inequalities nor logarithm directions were altered.

```python
from pathlib import Path
src = Path("prefix.cpp").read_text()
assert "diag[80][160]" in src
src = (src.replace("table[9][768][160]", "table[9][768][162]")
          .replace("L2<160", "L2<162")
          .replace("loss[14401][160],diag[80][160]", "loss[14401][162],diag[81][162]")
          .replace("f<=159", "f<=161")
          .replace("min(f,79)", "min(f,80)")
          .replace("hi>79", "hi>80")
          .replace("mx>159", "mx>161"))
Path("prefix161.cpp").write_text(src)
```

```sh
g++ -O3 -std=c++17 -fsanitize=undefined,bounds -fno-sanitize-recover=all prefix161.cpp -o prefix161
./prefix161 24 80 161 161 5
./prefix161 23 23 161 161 5
```

Tested on GCC 14.2.0 with no external optimization solver. As with the parent verification, the arithmetic search is exact and its mathematical scope depends on the written structural reductions.
