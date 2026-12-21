# The third interior-site erasure costs exactly 14 adaptive attempts

In the strict [interior-gap model](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md) the full adaptive sequence for 0,1,2,3 announced whole-site erasures is **10, 11, 13, 14**. At three erasures the least possible largest prime divisor receipt is **73**, even if more attempts are allowed. Four erasures are impossible by [Hardy's exact terminal cut](https://github.com/eliottcassidy2000/math/blob/785078740be379696eee2c52b7f8c1b3d280f5c1/research/hardy-gilbreath-interior-erasure-three-cut-obstruction.md). This proves the finite fixture only.

## Lower bounds

Reserve all three losses for the overlap. Erase its first attempt. Even without forbidding that lost site for subsequent requests, the two remaining losses need five overlap attempts by [Gauss's exact two-erasure tree and lower bound](https://github.com/eliottcassidy2000/math/blob/8906291de1e35016f2f8c6694edda6b4a25985f9/research/gauss-gilbreath-interior-marks-two-erased-sites.md). Hence six overlap attempts, plus eight successful isolated reports, are necessary. Interleaving isolated reports cannot evade the argument: on this adversary they always succeed and have no bearing on an overlap rival, so between overlap attempts their successful outcomes can be supplied without changing the induced overlap tree.

At divisor cap 72, exact replay leaves the first terminal-cut rival with only three solo rejection sites, 435643, 435735 and 435737. At cap 73 it gains 435591, via factor 73. All other sites outside the original four-site cut jointly pass regardless of cap. At cap 72, adding 435591 with its truncated factors still introduces no joint conflict; this is checked below. Erasing those three sites defeats any tree at cap 72.

## Upper bound and replay

All calls report the strict gap mark and every positive odd divisor prime through 73. Start on the eight isolated panels with Hardy's four singleton sites per panel (each actually uses cap 59). If j erasures occur there, use the overlap strategy with 3−j losses and respectively 6,5,3,2 attempts. This costs at most 14 in every branch. Gauss's five-attempt tree verifies at cap 73, as do the previous smaller-budget trees. The six-attempt tree is below. A retry list stops after the first success, and a missing branch has already exhausted the loss budget.
```json
{
  "probe": 435705,
  "pass": {
    "probe": 435643,
    "pass": {
      "retry": [
        435591,
        435689,
        435693,
        435765
      ]
    },
    "erase": {
      "probe": 435591,
      "pass": true,
      "erase": {
        "probe": 435689,
        "pass": {
          "retry": [
            435735,
            435737
          ]
        },
        "erase": {
          "probe": 435693,
          "pass": {
            "probe": 435735,
            "pass": true
          }
        }
      }
    }
  },
  "erase": {
    "probe": 435643,
    "pass": {
      "probe": 435591,
      "pass": {
        "retry": [
          435689,
          435693,
          435695
        ]
      },
      "erase": {
        "probe": 435689,
        "pass": true,
        "erase": {
          "probe": 435693,
          "pass": {
            "probe": 435767,
            "pass": true
          }
        }
      }
    },
    "erase": {
      "probe": 435591,
      "pass": {
        "probe": 435689,
        "pass": {
          "retry": [
            435581,
            435767
          ]
        },
        "erase": {
          "probe": 435693,
          "pass": {
            "probe": 435767,
            "pass": true
          }
        }
      },
      "erase": {
        "probe": 435689,
        "pass": {
          "probe": 435581,
          "pass": {
            "probe": 435735,
            "pass": true
          }
        },
        "erase": null
      }
    }
  }
}
```

For exact feedback reproduction, use Gauss's replay block defining `feedback`, change the factor line in that block to `const F=X.map(x=>factor(x).filter(p=>p<=73))`, call it with LIMIT=6 and use `solve([],[],LIMIT,3)` instead of two losses. Equivalently validate the displayed tree by building Gauss's pair masks and checking each terminal state's union of singleton and pair vetoes is the full rival set. For the cap lower bound, repeat with cap 72 and at the root let `b=1n<<18n`. Verify that `X.filter((_,i)=>S[i]&b)` is exactly [435643,435735,435737], and for every pair i,j outside that set, including 435591, verify `!(J[i][j]&b)`. Pair consistency suffices because every feasible phase constraint is a congruence modulo a prime and the distinct prime constraints combine by CRT. Site erasures and physical attempts are charged here, not the number of divisibility bits.
