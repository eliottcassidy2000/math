# Rotated expanding Collatz words: exact simultaneous marked-height cutoff
2026-12-23. Builds on Zero-Regiment's exact ascending spine, but allows every valuation word and keeps the physical starting height in the same modular comparison.

For a finite odd-accelerated plus-Collatz valuation word W=(v1,...,vh), vi>=1, write S=sum vi and
```
 T_W(x)=(3^h*x+C)/2^S,  C=sum_{i=0}^{h-1} 3^(h-1-i) 2^(v1+...+vi).
```
Assume 3^h>2^S, and D=3^h-2^S>0. Reduce the negative rational fixed point -C/D=-c/d with gcd(c,d)=1, d odd and not divisible by3.

## Every expanding word has an entirely rising orientation
Rotate W immediately after the minimum of the partial log products j*log 3-(v1+...+vj)*log 2 over one block (including index 0). Because total drift is positive, all nonempty rotated partial log products are strictly positive: equality cannot occur between positive powers of 2 and 3. Each affine offset is positive, so every prefix of that rotated block is strictly above the block's initial x, whenever the word is realized on a positive x. Each completed block increases the start, therefore every prefix of any number of repeated rotated blocks stays above the original anchor. Conversely for an orientation with some partial slope <1, that named prefix drops below x for every sufficiently large compatible x, by its exact affine inequality. No randomness assumption is involved.

## Exact repeated cylinder and simultaneous local chart
In Z_2 the inverse branch for valuation v maps an odd y to (2^v y-1)/3, an odd integer of Z_2 with the indicated exact valuation. Its iterated inverse contraction has fixed point -c/d for the periodic word W. A positive odd n realizes exactly K consecutive copies of W iff
```
 d*n+c == 0 mod 2^(KS+1).
```
Proof: the repeated inverse affine map sends the full odd 2-adic cylinder to precisely one odd congruence class mod 2^(KS+1); its fixed point belongs to that class. Equivalently, the terminal odd variable is the one free high coordinate, not merely a parity sum.

Let M be any odd chart modulus coprime to d. Impose the same fixed-point residue -c/d mod M. Every block boundary then has exactly the same modulo-M label, and all intermediate phases in each block repeat as well (since the valuation inverses of 2 exist mod M). This can hold across arbitrarily many primes simultaneously. The exact simultaneous lift is
```
 X=2^(KS+1)*M,
 n=(t*X-c)/d,   t*X==c mod d,
```
where t is the least positive residue representative mod d with tX>c (for X>c, 1<=t<=d). Thus the least positive witness within these same charts is known exactly, and for X>c has
```
 (X-c)/d <= n <= X-c/d.
```
Its final height satisfies d*T_W^K(n)+c = (3^(hK)/2^(SK))*(d*n+c). The residue t varies periodically in K with a divisor of ord_d(2^S) (trivial if d=1). So keeping an actual common marked lift turns arbitrary modular closure into an explicit logarithmic height cost KS+1+log2 M-log2 d (up to the exact representative factor). Conversely a height bound H can only accommodate K for which X<=dH+c; no fixed modular observer by itself forces a first descent.

If M is not coprime to d, the fixed-point label may fail to exist, rather than the arithmetic cylinder failing. The affine transfer on prime powers away from 3 is a finite permutation, with some periodic power, while at 3 the fixed-point denominator is automatically a unit. Hence longer block-period observers can still be arranged on arbitrary finite odd chart banks; the exact minimal representative analysis above is for the fixed label when it exists.

## Physical examples and replay
W=(1,2) has h=2,S=3,C=5,d=1, fixed -5. The least marked positive seed for K repetitions with that exact accelerated valuation word is 2*8^K*M-5, not the unmarked shortcut-110 spill variant with an even terminal. The complete valuation word's parity condition accounts for the factor two. For M=19,K=1,2,3 the seeds are 299,2427,19451 and all block boundaries are congruent -5 mod19. The spine word W=(1) fixes -1 and gives the exact 45-step pure rising register already noted in this seminar. W=(1,1,2) has slope 27/16>1, with fixed point -19/11; chart prime 11 is forbidden for a *fixed* label, but can be handled by a longer periodic bank.

```python
from math import gcd
def step(x):
    y=3*x+1;v=(y&-y).bit_length()-1
    return y>>v,v
def formula(W):
    C,S=0,0
    for v in W:C,S=3*C+2**S,S+v
    D=3**len(W)-2**S
    g=gcd(D,C)
    return C//g,D//g,S
for W in ((1,2),(1,1,2),(1,1,1,2),(1,2,1)):
    c,d,S=formula(W)
    for M in (1,19,21,35,143):
        if gcd(M,d)>1:continue
        for K in range(1,6):
            X=2**(K*S+1)*M
            t=(c*pow(X,-1,d))%d if d>1 else 1
            if t==0:t=d
            while t*X<=c:t+=d
            n=(t*X-c)//d
            y=n
            for _ in range(K):
                assert (d*y+c)%M==0
                for v in W:
                    y,w=step(y);assert v==w and y>n
            assert (d*y+c)*2**(K*S)==3**(len(W)*K)*(d*n+c)
```
Every listed W above has positive prefix drift; the general rotation argument proves such an orientation for any expanding word.

Three links: [negative cycle shadow](../05-knowledge/results/collatz_negative_cycle_shadow_20261004.md) identifies the actual negative fixed rational, [marked affine return](../05-knowledge/results/mobius_affine_source_return_20261011.md) retains the offset, [integer itinerary](../05-knowledge/experiments/integer_stabilizer_20261019.py) preserves named branch labels. This is the cycle-rotation analogue of the first-hit Gilbreath boundary and the tournament cyclic register: a recurring local observer may coexist with a strictly rising geometric lift, but its height cost becomes exact. The theorem gives a usable boundary for descent and automaton models, not a counterexample to Collatz.
