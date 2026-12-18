# Two Petersen suppressions attain the crossing minimum in one paid frame

The [one-frame construction](https://github.com/eliottcassidy2000/math/blob/938d6e7f420afaf8b072d0ab77801532c83df73b/research/harborth-simultaneous-petersen-kuratowski-marked-integral-drawing.md) can support **two** marked K3,3 exits simultaneously, each at its own crossing minimum, while keeping the same K5 anchors and the two-crossing Petersen drawing. All edges in the four drawings have integer lengths on a common integer grid. This attains the two-exit limit of the [relative three-distance peeling method](https://github.com/eliottcassidy2000/math/commit/2b7168e4ce9da022d4c8e1083afd55b58372f949), which rules out three exits for that method, not for arbitrary geometry.

Use the same five anchor coordinates A_i and Petersen edges as the one-exit construction. For the preliminary moving points B_i=A_i+t d_i, replace the directions by
```text
6 16
-14 -11
-13 1
9 44
-48 -18
```
Delete either label 0 or label 7 and smooth its three neighbors. For 0 add chords 36,29,78. For 7 add chords 80,91,34. The six surviving vertices in the second exit have shores {0,3,9} and {1,4,8}. In the total union, eliminate the moving labels 5, 7, 6, 8, 9; their remaining-neighbor lists are {7,8,0}, {6,2,8}, {9,1,3}, {9,3,0}, {4,2,1}. Reverse this order using the three-rational-distance density theorem, preserving the determinant signs, and clear one common denominator. K5 is already paid on the pinned anchors.

For the exact determinant replay, use the `lead` and `crossings` functions with the original anchor integer numerators from the [one-exit proof](https://github.com/eliottcassidy2000/math/blob/938d6e7f420afaf8b072d0ab77801532c83df73b/research/harborth-simultaneous-petersen-kuratowski-marked-integral-drawing.md), replacing the direction list. The following extra checks specify the two reduced edge lists and all open crossings:
```python
delta = [(0,0)]*5 + [[6,16],[-14,-11],[-13,1],[9,44],[-48,-18]]
EP = [[0,1],[5,7],[5,8],[0,4],[6,7],[1,3],[6,9],[2,3],[2,4],[8,9],[0,5],[1,6],[2,7],[3,8],[4,9]]
K0, K7 = [[[6,7],[6,9],[2,3],[8,9],[2,7],[3,8],[3,6],[2,9],[7,8]],[[0,1],[0,4],[1,3],[8,9],[3,8],[4,9],[8,0],[9,1],[3,4]]]
assert all(lead(*v) for v in combinations(range(10),3))
def normalized(E):
    return {frozenset((frozenset(a),frozenset(b))) for a,b in E}
assert normalized(crossings(EP))==normalized([((5,8),(2,4)),((1,3),(6,9))])
assert normalized(crossings(K0))==normalized([((2,3),(7,8))])
assert normalized(crossings(K7))==normalized([((8,9),(3,4))])
```

Both new suppressed pictures cross one old edge with one new chord, whereas the earlier single-exit witness crossed two new chords. Thus the joint condition does not ask you to preserve the old crossing pairs. It asks you to keep a realizable marked arrangement for all exits. This is a geometric selection theorem; no Pollock height or five-term bound follows.
