# Linear debt on both dyadic rays of a dominant prime gap

[Hadamard's dominant-gap rank-one pulse](https://github.com/eliottcassidy2000/math/blob/77b29549cf5a3e5948af00b58cc9dbf18b7a59a3/research/hadamard_gilbreath_pintz_prime_pulse_fibonacci_defect_20261214.md) uses [Pintz's dominant-gap theorem](https://arxiv.org/abs/1504.06860) to put a gap much larger than its neighbors in actual consecutive-prime windows. It controls all cells via Fibonacci bounds. On **dyadic depth rows** every hot cell has a simpler sharp linear debt bound, and this particular bound does not require a global Fibonacci guard.

Start from one marked M with all other input gaps positive integers at most B. For depth t≥1 a cell whose source interval has M at an endpoint has one marked child and one entirely unmarked driver at each of its t cuts. The first driver is at most B. Every driver at subsequent cuts is at most B−1, because it has only positive original inputs between 1 and B, its first difference row is bounded by B−1, and later rows cannot increase their maximum. Consequently if M>B+(t−1)(B−1), every marked comparison on this edge wins and the cell is

    M − sum_(r=0..t−1) driver_r,
    0 ≤ M−height ≤ B+(t−1)(B−1).

Induct along the edge: before the next subtraction the remaining marked value exceeds the next driver, by the strict bound on the entire budget. The bound is attained exactly along one ray by taking the immediately adjacent small gap B and all farther gaps 1. Its driver stream is B, B−1, B−1,…, since the first all-small difference row has a single edge pulse. The two rays use disjoint unmarked inputs, so the same choice attains the bound on both when the window has t neighbors on each side. This sharpness is for bounded integer inputs, not for the actual small gaps supplied by Pintz.

At depth t=2^j, the Pascal indicator has only two nonzero coefficients: over F₂, (1+X)^t=1+X^t. Thus these endpoint-source cells are **all** the hot sites at that depth (one can be absent near the boundary). On the actual Prime-Pintz windows the full Fibonacci guard still certifies the cold/hot split everywhere if desired, but the hot edge debt itself is only linear in t. The two large entries have difference equal to the difference of their separate accumulated driver streams; neither their equality nor the status of any cold interior comparison follows from one dominant gap.
