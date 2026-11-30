# A fixed eight-vertex path from the compensated seed to the spacer family

**FINITE-EXACT and PROVED continuation.** Starting at the actual height-25 root in [the compensated chart](CHILDREN.md), one can follow the binary address of every $h_k=25+34\cdot2^k$ for $k\ge1$. The finite part has target heights
$$25,\quad27,\quad29,\quad33,\quad41,\quad59,\quad93.$$
It ends at the exact labelled board $B(A,4,1)$, where $A=(38,60,56,17,33,8)$. Each subsequent zero digit adds one ordered spacer and changes $h$ to $2h-25$. The first such heights are 161, 297, and 569. The affine family and its sevenfold partners are proved in [the rooted-coefficient calculation](CHILDREN.md).

To attach the stem to the seven-vertex chart root, list its old vertices in the new order $(0,1,2,4,6,3,5)$. Its outgoing masks become $(102,124,104,81,101,72,0)$. Reversing $\{2,4\}$ leaves height 25 and makes the board exactly $A$ followed by the sink 6. Adjoin the sink 7 to obtain the eight-vertex start below. From this point all six finite digit moves use only old-edge flips. The pair labels stay fixed; the reported heights are after both flips when a row has two.

| Digit appended | Flipped pairs | Height |
|---|---|---:|
| Start | — | 25 |
| 1 | $\{0,2\},\{0,5\}$ | 27 |
| 0 | $\{1,5\}$ | 29 |
| 0 | $\{0,5\},\{6,7\}$ | 33 |
| 0 | $\{1,5\},\{5,7\}$ | 41 |
| 1 | $\{0,2\},\{4,7\}$ | 59 |
| 0 | $\{5,7\},\{6,7\}$ | 93 |

The start has masks $(230,252,248,209,225,200,128,0)$ and the last board has masks $(230,252,248,209,97,200,128,16)$. Thus the net effect of all six digit steps on incidences is the single reversal from $4\to7$ to $7\to4$. Vertex 6 is the spacer and 7 is the terminal. Every extra spacer loses to the six core vertices and the earlier spacers, and beats the terminal. This realizes the whole subsequent zero run without retuning. The finite binary address is $100010_2=34$ in the coordinate $d=(h-25)/2$.

Run `python3 -B children.py` in this directory. The [exact checker](children.py) verifies the root bridge, all six heights and equality to the labelled spacer board.
