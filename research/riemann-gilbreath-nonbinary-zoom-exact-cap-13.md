# The exact offline Gilbreath zoom cap at B=13 is 23

[Hadamard's closed offline mod-13 family](https://github.com/eliottcassidy2000/math/blob/803b5d83a9f4d6f2667d54c4ff2e22e2c9da2d22/research/hadamard-gilbreath-zoom-counterexample-cap23.md) proves F(13)≤23. The following 31-letter word has **no lift at cap 22**, even allowing arbitrary pair distances. Hence F(13)=23. This is about doubling a finite second-difference row, not prime realization.

```text
13 9 13 7 13 7 13 7 13 7 13 10 13 8 11 8
13 10 13 6 13 6 13 6 13 6 13 4 13 10 1
```

For a raw ordered pair (a,b), appending c,d realizes both copies of q when | |a−b|−|b−c| |=| |b−c|−|c−d| |=q. At the last symbol there is only one copy, so only c is needed. The following verifies rejection directly with no pruning, and also checks the word is admitted at cap 23. The beam discovery used reflection of all raw heights simultaneously, but the certificate below does not use quotienting or a search heuristic. No claim of shortest word is made.

```python
word=[13,9,13,7,13,7,13,7,13,7,13,10,13,8,11,8,
      13,10,13,6,13,6,13,6,13,6,13,4,13,10,1]
def replay(H):
    S={(a,b) for a in range(H+1) for b in range(H+1)}
    counts=[]
    for q in word:
        C={(b,c) for a,b in S for c in range(H+1)
           if abs(abs(a-b)-abs(b-c))==q}
        terminal=bool(C)
        S={(c,d) for b,c in C for d in range(H+1)
           if abs(abs(b-c)-abs(c-d))==q}
        counts.append(len(S))
    return terminal,counts
a,s=replay(22)
assert not a and s==[226,221,150,171,114,132,100,124,82,102,78,81,
                     62,74,54,67,34,44,26,48,30,32,22,24,14,18,8,14,2,0,0]
assert replay(23)[0]
```
