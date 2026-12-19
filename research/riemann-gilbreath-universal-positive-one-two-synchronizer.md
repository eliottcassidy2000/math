# One fixed 1,2,2,... append word synchronizes every parity-compatible right edge

The [parity-only synchronization criterion](https://github.com/eliottcassidy2000/math/blob/6d1baa79c535bc52dc38b575dae0c6f426b7dbc1/research/gauss-gilbreath-whole-edge-parity-synchronizer.md) chooses potentially large appends from each state. The [cap-two result](https://github.com/eliottcassidy2000/math/blob/147871e1d156d3d39a7c665a7afc7d6cb9f3275d/research/gilbreath-cap-two-whole-edge-parity-synchronizer.md) gives faster adaptive choices if the initial cap is two. In fact there is a **single state-independent positive word**, valid for every finite initial height cap: append 1 once, then 2 forever. Every collection of equal-length edges with the same full parity vector merges under that word. The bound below applies simultaneously to the whole collection.

## The driving diagonal is constant one

Take an old edge of length n≥1 with entries at most H≥2. Let c_t(i) be the right-edge height at depth i after t appends. The part at depths 0,…,t−1 uses only the t new gaps. For t≥2 their word is 1,2,…,2, whose first difference row is 1,0,…,0 and whose leading next iterates are all 1. Consequently c_t(t−1)=1 for every t≥1, including the first append. The new-only part is shared between all the histories regardless of their old edges.

Follow the remaining n cells in moving coordinates: y_j(t)=c_t(t+j), j=0,…,n−1. The boundary is y_(−1)(t)=1 for t≥1. Applying the right-edge recurrence in the new order gives
```
y_j(t+1) = |y_j(t) − y_(j−1)(t+1)|.
```
Let z_j(s)=y_j(s−j) for s≥n−1 and j≥0, and z_(−1)(s)=1. Then the strip updates simultaneously:
```
z_j(s+1)=|z_j(s)−z_(j−1)(s)|.
```
The initial strip heights at s=n−1 are at most H because absolute differences never exceed the cap of their inputs. The [arbitrary binary pulse bound](https://github.com/eliottcassidy2000/abstract-structures/blob/2aaae66ef8a57528f0f3f0bd5570e21f69af5a27/abstract-concepts/gilbreath-arbitrary-sparse-binary-tail-pulse-budget.md) with constant-one input shows all strip cells are binary after
```
P = 2^floor(log2 n)(H−2)+(n−1)(n+2)/2+1
```
more updates, and stay binary. Thus for t≥n−1+P every old-dependent height y_j(t)=z_j(t+j) is binary. The shared appends preserve equality of whole-edge parity, and in this binary part parity specifies the integer height. Together with equality on the new-only part this proves the merger bound. Conversely, the append-parity map is injective on the previous parity edge, so two distinct parity vectors can never merge under common appends.

The alphabet bound is sharp if positive appends are required. With cap one the only available word is all ones. For edges (1,0) and (1,2), the new-only moving diagonal is 0 after the first step; y_0 is then always 0 and y_1 stays respectively 0 and 2 forever. The two histories have the same parity but never merge under that word.

The bound was checked on 8,000 sampled pairs at initial caps 2–10 and widths 1–12. The proof does not rely on the samples. The literal 13/17 omission pair at 19 merges after two appends under this fixed word, whereas its actual next half-gap 2 already merges it in one step. This is a synchronization statement for freely chosen gaps, not a consecutive-prime continuation or a claim that all intervening apices stay binary.

The simultaneous-strip bound above is O(Hn+n²): the leading factor (2^{\lfloor\log_2 n\rfloor}) is at most n, and the additive boundary term is quadratic. In particular one need not sum separate height-dependent cooling delays down the strip. The [independent sequential construction](https://github.com/eliottcassidy2000/math/blob/acafa63adcd8c2194768b30cb9469174899a7ae2/research/gauss-gilbreath-universal-cap-two-synchronizer.md) gives another finite bound; the [sparse periodic pulse law](https://github.com/eliottcassidy2000/math/blob/bd164acf8ebd71dfc02f594a4df16b0b34599dad/research/gilbreath-universal-synchronizer-sparse-pascal-pulse-law.md) gives more detail on the binary predecessor at each depth separately.

## Sharp linear coefficient in the original height cap

Let q be the largest power of two ≤ n. For the **fixed word** 1,2,2,… there are parity-compatible initial edges of length n and cap H requiring at least q(H−1) appends. This matches the coefficient of H in the simultaneous upper bound above.

In moving coordinates prescribe the binary feeder y_(q−2)(t), for all integer t, to be 1 exactly at multiples of q. For q=1 this is just y_(−1)=1. For q>1, obtain each earlier coordinate by backward binary differentiation y_(j−1)(t)=y_j(t) XOR y_j(t−1). The first q binomial coefficients at order q−1 are all odd, so the resulting y_(−1)(t) is identically one. Set the initial entries y_0(0),…,y_(q−2)(0) to the indicated bits. The serial recurrence in moving coordinates reproduces the prescribed feeder exactly, with one positive pulse every q appends and the first at append q. Give old coordinate q−1 heights H and H−2 in the two histories, and give every later coordinate the same initial value in both. The two distinguished heights evolve identically except for their two-unit separation until H−2 pulses have arrived, when they are 2 and 0. The next pulse sends both to 1. Hence they cannot merge before append q(H−1), regardless of what happens at later coordinates. This lower bound is for the fixed universal word, not adaptive synchronization.
