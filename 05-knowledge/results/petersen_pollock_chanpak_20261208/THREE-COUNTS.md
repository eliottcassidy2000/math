# Three consecutive odds in every window of a Petersen tower

Using the [same neighborhood bank](PETERSEN-PLUS-TWO.md), keep the new apex's contacts fixed and change the old neighborhood orientations. The three eleven-vertex out-neighbor mask rows are:
~~~
1806,1876,2016,1126,1325,1667,1201,283,1640,1240,128
1820,1613,2016,1380,1134,1219,1921,283,1586,1208,128
1806,1628,2016,1380,1133,1667,1441,283,1586,1240,128
~~~
All use the same balanced Petersen support orientation and a new apex with unique outneighbor 7. Their counts are \(40321,40323,40325\); with the apex doubled they are \(87705,87707,87709\). The one-exit argument from the first note gives at most two visits and common coefficient \(B=23692\). For every \(m\ge1\) they therefore realize
\[
 (47384\cdot2^m-54447,\quad 47384\cdot2^m-54445,\quad 47384\cdot2^m-54443).
\]
A centred repair by \(-2,0,+2\) is physically available at infinitely many increasing heights. This strengthens the two-point return. It does not place a window at a prescribed height, and no optimality outside this bank is claimed.
