# One hinge for the first wheel-13 word

Apply the [complete hinge test for the 27-letter word](https://github.com/eliottcassidy2000/math/blob/2ae52cc2438247e009e95e95930c1c0a1195e692/research/gilbreath-wheel11-one-hinge-complete-amplitude-classes.md) to the [35-letter representative](https://github.com/eliottcassidy2000/math/blob/930299e7f3602ccb0f025fd83e0e6656a02ebff8/research/littlewood-gilbreath-wheel13-first-exclusion-35.md), 11221212121212212212112211212121121.

The [sharp phase bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4602a780be8a3da54eed587b9225e722c500eac9/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) discards primes ≥19. All amplitude classes are allowed at 17 and exactly the nonzero classes are allowed at 13 at **every** location. At 11 there is no restriction except at locations 9,15,20,23,27, each with ten classes. At 5 and 7 every location permits at least one class. Consequently all 33 defect locations work in the unbounded-gap admissibility model. The all-prime amplitude test is periodic mod 5005=5·7·11·13, with 31,260 admissible pairs (location, amplitude class). For common absolute-difference residue 2, double the permissible amplitudes modulo each odd prime. None of this fixes an actual positive gap cap.

Replay, using c=1 and 1-based locations in the resulting display:

    from math import prod
    w = list(map(int,'11221212121212212212112211212121121'))
    s = [1 if sum(w[j:j+3])%3==2 else -1 for j in range(len(w)-2)]
    b = [0,0]
    for z in s: b.append(2*b[-1]-b[-2]+2*z)
    def mask(j,p):
        return {t for t in range(p) if any(
          len({(u+2*i*g+6*s[j]*t*max(0,i-j-1))%p
               for i,u in enumerate(b)})<p for g in range(p))}
    masks = [[mask(j,p) for p in (5,7,11,13,17)] for j in range(len(s))]
    assert all(S[3]==set(range(1,13)) and S[4]==set(range(17)) for S in masks)
    assert [j+1 for j,S in enumerate(masks) if len(S[2])!=11] == [9,15,20,23,27]
    assert all(S[0] and S[1] for S in masks)
    assert sum(prod(map(len,S[:4])) for S in masks)==31260
