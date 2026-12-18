# Eight deletions to saturation, but contact directions change the edit cost

The [edit frontier](https://github.com/eliottcassidy2000/math/blob/5ae11e41b486cc2b8fd756d6a52594998b0cf850/research/split-witt-eight-cube-frontier-edit-distances.md) compares 20 isolated centers to the 21- and 22-center boards. At the other end, every one of the five optimal 20-word distance-three code classes needs exactly **eight deletions** to reach a 32-center saturated board (retaining twelve and adding twenty). But selecting the target's named contact-direction profile exposes large differences.

Use the class order of the [Östergård–Baicheva–Kolev supplement](https://users.aalto.fi/~pat/72.html). Each cell gives the minimum deleted centers and then the count of labelled targets attaining that minimum at the indicated direction count.

| 20-word source class | 1 direction | 2 directions | 4 directions | 8 directions |
| --- | ---: | ---: | ---: | ---: |
| 1 | 11 (8) | 8 (2) | 8 (2) | 9 (8) |
| 2 | 8 (2) | 8 (4) | 8 (6) | 8 (4) |
| 3 | 11 (32) | 10 (80) | 8 (16) | 8 (16) |
| 4 | 10 (2) | 8 (2) | 8 (4) | 8 (2) |
| 5 | 10 (16) | 8 (16) | 8 (32) | 8 (16) |

In particular the single-direction (parallel-contact) rule is optimal for only one of the five classes. It costs three extra deletions in classes 1 and 3. The third class can use four or eight directions at minimum but cannot use one or two. Once the direction restriction is lifted the five classes tie at eight deletions, unlike their local edits to 21 and 22 centers.

## Complete finite test

Every saturated board consists of two extended-Hamming cosets by the [orbit classification](https://github.com/eliottcassidy2000/math/blob/ff74a9a2efec486fefbbfede0b449cf64845a73a/research/hardy-split-witt-eight-cube-saturated-contact-orbits.md), which gives exactly 240 candidates in each parity and fixes the direction count by the linear intersection. For each source C, scan the 57,600 pairs. The number of deletions is 20−|C∩(A∪B)|; counting at the maximum overlap gives each cell. The following works after the orbit note's Python block; obtain the supplement from the (8,20,3) link on the authors' page and pass its text to replay.

```python
def replay(supplement):
    a=list(map(int,supplement.split()))
    assert a[:3]==[5,8,20] and len(a)==107
    C=[set(a[3+21*i:23+21*i]) for i in range(5)]
    shores=[{},{}]
    for M in spaces:
        M=set(M)
        for b in range(256):
            shores[b.bit_count()%2][key(x^b for x in M)]=M
    assert [len(s) for s in shores]==[240,240]
    out=[]
    for src in C:
        stats={j:(-1,0) for j in (1,2,4,8)}
        AA=[(len(src.intersection(A)),S) for A,S in shores[0].items()]
        BB=[(len(src.intersection(B)),T) for B,T in shores[1].items()]
        for a,S in AA:
            for b,T in BB:
                j=16//len(S&T)
                k,c=stats[j]
                if a+b>k: stats[j]=(a+b,1)
                elif a+b==k: stats[j]=(k,c+1)
        out.append([(20-stats[j][0],stats[j][1]) for j in (1,2,4,8)])
    assert out == [[(11,8),(8,2),(8,2),(9,8)],[(8,2),(8,4),(8,6),(8,4)],[(11,32),(10,80),(8,16),(8,16)],[(10,2),(8,2),(8,4),(8,2)],[(10,16),(8,16),(8,32),(8,16)]]
    return out
```
This compares fixed labeled sets in the same cube. Neither direction statistics nor these edit distances imply a higher-dimensional packing optimum or arithmetic gluing.
