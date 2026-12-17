# Five actual hot carries cool together, but their cap box does not

The [adjacent-hot theorem](https://github.com/eliottcassidy2000/math/blob/09e4cae3c19c27232ad2e83effa2803e9c44363f/research/gilbreath-adjacent-hot-carries-exact-reset-budget.md) uses the consecutive prime edge at 1279, 1283 and 1289 to cool two hot carries in five steps. Following that same binary suffix through the five appends ending at 1301, all five actual carries are initially hot and all five become binary at the same fifth step. But even the coordinatewise caps equal to their observed initial heights do **not** certify the same seam. The worst time in that box is exactly ten; replacing the last four exact caps by eight raises it to eighteen.

At 1279 the first terminal binary coordinate is 3 (zero-based). Align later right edges by shifting one coordinate per append. The five initial carries on 1283, 1289, 1291, 1297, 1301 are `[3,4,2,4,2]`, and the suffix drive starts `10001`. With a left-to-right sweep, replace each carry by its absolute difference from the just-updated carry immediately to its left. After five steps their joint state is `[1,1,1,1,1]`. A replay of the exact integer prime rows (trial division through 1301) independently gives the same vectors. None was assumed binary before the seam.

If the first carry stays fixed at 3 and the last four independently range from zero to their actual heights, 213 of the 225 configurations are entirely binary at step five. For example `[3,1,0,4,0]` has final state `[1,0,1,2,2]`, despite the first *three* being binary. The worst coordinatewise permanent cooling times in that box are `[5,5,5,10,10]`. With caps `[8,8,8,8]` for the last four they are `[5,5,15,16,18]`. This retains the marked initial state; even replacing it by the smallest containing independent cap box can double the certificate length on the same true-prime drive. The fact that the first two (or three) cool does not imply same-seam cooling of the remainder.

```python
from itertools import product
drive = [1,0,0,0,1,1,0,0,0,1,0,1,1,0,0,0,1]
def trial(initial):
    state = list(initial)
    last_hot = [0 if x>1 else -1 for x in state]
    five = None
    for i,b in enumerate(drive,1):
        for j,x in enumerate(state):
            b = state[j] = abs(x-b)
            if b>1: last_hot[j]=i
        if i==5: five=state[:]
    return five,[x+1 for x in last_hot]
assert trial([3,4,2,4,2])[0] == [1,1,1,1,1]
assert trial([3,1,0,4,0])[0] == [1,0,1,2,2]
for cap,want,count in [
    ([4,2,4,2],[5,5,5,10,10],213),
    ([8,8,8,8],[5,5,15,16,18],3322)
]:
    ans = [trial([3,*a]) for a in product(*(range(c+1) for c in cap))]
    assert [max(y[j] for _,y in ans) for j in range(5)] == want
    assert sum(max(x)<=1 for x,_ in ans) == count
    assert max(want)<=len(drive)
```

Once the whole cascade is binary, the all-binary state set is invariant under further binary drive. Thus the last maximum in each vector is a permanent guarantee, not an artifact of a truncated scan. For individual coordinates in these scans the bound also lies strictly after the last hot time for every upstream coordinate when needed, so no future rebound is possible. This is one replay with a guaranteed binary suffix on an actual prime edge, not a uniform renewal theorem for consecutive primes. The older [inverse-Pascal tail certificate](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/gilbreath_binary_tail_block_certificate_inverse_pascal_20261214.md) gives the row alignment; the [weighted one-hot fold](https://github.com/eliottcassidy2000/abstract-structures/blob/6bb58a082680be49e0cea393344ef6455c0a718c/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md) applies after enough upstream carries have cooled.
