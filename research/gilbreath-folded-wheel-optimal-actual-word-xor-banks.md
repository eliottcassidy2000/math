# Exact minimal fixed XOR bank for the late folded Gilbreath window

This resolves the concrete compression question raised by [Euler's actual-word bound](https://github.com/eliottcassidy2000/math/blob/4b80d4441d818d0978fe8099f7d18983720578a3/research/gilbreath-folded-affine-rank-vs-actual-two-read-bank.md), extending our [joint affine rank computation](https://github.com/eliottcassidy2000/math/blob/355e7aeedd5b479b85a4d43716bc384004fd27d9/research/gilbreath-wheel-folded-nfa-exact-affine-rank.md). On the actual wheel2203 feasible language of the hardest interval [967770,968288], the *information lower bound* is attained by fixed linear XOR reads at every sampled late depth. The affine hull is far larger than the word language.

At each depth cut the exact minimized NFA at every singleton layer (Cartesian factorization). Enumerate distinct suffix words by dynamic programming on each factor. Since all labels at these depths are <=15 and the parity at each coordinate is fixed by the original mod-4 word, the three selected planes 1,2,3 identify the exact integer word. Each depth shown below has exactly one nonconstant factor. The maximum labels at depths 140,145,150,155,160,165 are respectively 15,12,10,9,3,2.

    depth   variable block   words  affine rank  differences incl0  optimum XOR reads
140	[286,376)	105	50	4883	7
145	[281,372)	58	35	1488	6
150	[277,366)	28	22	362	5
155	[272,360)	20	15	179	5
160	[267,318)	6	5	16	3
165	[267,268)	2	1	2	1

The lower bound ceil(log2(words)) holds for any fixed binary read scheme identifying the whole word. Below are explicit physical XOR masks attaining it. Pack the bits of the variable block as

    x = sum_(i=l..h-1) sum_(j=1..3) bit_j(word_i) * 2^(3(i-l)+j-1).

Each mask is a hexadecimal integer, with the least significant bit referring to plane1 at position l. Read parity(x & mask) in the displayed order. In each case the stated number of distinct codes was obtained on the entire distinct-word language (no sampling). All other row coordinates are determined by that same feasible-language graph.

## Depth 140, 7 reads

```
80080407082000006c00000000000402282800006f0000000000000048080008192
80080000402000000820000400000c02280800008d000000004000808828000829a
80000402000006000000000000002680800000580000000400080080400281e2
8000500000000480000040000080220280000ce00000000000080880c0028038
80080404000000004c20000000000c02002800008d0000000000008040280020028
80403400000000020000400000800682800002000000000000000c82400201d2
80000005482000006c20000000000802402c0000a20000000040008048000008178
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 1 4 5 7 8 9 10 11 12 13 14 16 17 18 20 22 23 24 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 45 46 47 48 50 52 53 54 57 59 60 61 62 63 64 65 66 67 70 71 72 73 75 76 77 78 79 81 82 83 84 85 86 87 89 90 91 92 93 94 95 96 97 98 99 100 101 102 104 105 106 109 110 112 113 114 115 116 117 118 120 121 122 123 124 125 126 127
```

## Depth 145, 6 reads

```
80000400000000000000000000000000000000004c8000000000080000008201031
40000000001040000000000000000000000090000000000108040048200080
8000040000000001048000000000000000000005a00000000000188000000201271
88000200000048000000000000000000004818000000000280000048200059
80002c0000000001000000000000200000000000a88000000000088040048001058
88000200001040000000000000000000005250000000000100040048000281
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 1 2 3 4 5 6 7 9 10 13 15 16 17 18 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 47 48 49 50 51 52 53 54 55 56 57 58 59 60 61 62 63
```

## Depth 150, 5 reads

```
4000000000000000000000000000000000000004000000001000000004900004b
40000000000000000000000000000000000001083000000010001000009200013
40000000000000000000040000000000000041000000000009000000200010
40008000000000000000000040000000000001083000000010010000009000058
400080000000000000000000400000000000010c000000001000800004120001a
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 1 3 4 5 6 7 9 10 11 12 13 14 15 16 17 18 20 21 22 24 25 26 27 28 29 30 31
```

## Depth 155, 5 reads

```
2000000000000000000000000000000000000010c300000100000000100000000b
c000000000000800100000000a
2000000000000000000000000000000000000002c300000100000800004000000a
12c3000000000018000040000002
2000000000000000000000000000000000000000c1000001000008001040000008
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 3 4 5 7 9 10 11 13 14 15 17 18 19 21 26 27 28 29 31
```

## Depth 160, 3 reads

```
1000000000000000000000
40000000000000000000000001
40001000000008001000000000
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 1 3 4 5 6
```

## Depth 165, 1 reads

```
1
```
Sorted observed codes (least significant code bit is first listed mask):
```
0 1
```

## Construction and exact replay

First enumerate the actual word set S via backward set DP: at a vertex take the union over its outgoing labelled edges of the label prepended to the target suffix words. Start with the empty terminal word. At each singleton cut the full accepted language is the Cartesian product of these factors, so the enumeration is not a relaxation. The pinned [original NFA certificate](https://github.com/eliottcassidy2000/math/blob/d1922aea7c79f3ac3e52aefb3d28845735d5e0c9/research/gilbreath-two-anchor-wheel-2203-all-completions-by216.md) gives the wheel and fold construction.

Subtract one word and choose a basis of the affine span using actual word differences. Assign k-bit labels to the independent basis vectors and search on those labels to make the actual words injective, not to make all 2^rank affine words injective. A collision count score is sum over output buckets of binom(size,2); update one basis label at a time. Every claimed optimum is certified by the explicit hexadecimal masks above, independent of the heuristic search. To turn the basis map into masks, perform elimination on the actual packed basis vectors while carrying their assigned k-bit values. Work backwards through pivot positions and set nonpivots to zero. This constructs the linear map on actual physical bit coordinates.

Replay on each enumerated word x:
```js
function pc(x){let p=0;while(x){x&=x-1n;p^=1}return p}
function verify(words,hex){
 const masks=hex.map(s=>BigInt("0x"+s));
 const codes=new Set(words.map(x=>masks.reduce((c,m,i)=>c|(pc(BigInt(x)&m)<<i),0)));
 if(codes.size!==words.length)throw Error("not injective");
 return {words:words.length,bits:masks.length,optimal:masks.length===Math.ceil(Math.log2(words.length))};
}
```

Every row of the table is exact. The depth-140 improvement is especially large: 50 affine directions, 105 actual words, and just seven fixed XOR reads, optimal even among arbitrary binary read functions. At depth150 22 affine directions compress to five reads for 28 actual words. Depth166 is one exact word and needs zero.

Three prior structural ingredients are now the same compiler: the tournament bit-plane reflection keeps named physical coordinates; the shortened Piret bank uses only the actual difference set rather than the ambient affine space; the Ferrers/NFA singleton cuts factor the language before choosing a read bank. This result determines the full finite word, a stronger target than distinguishing its wall outcome. It does not turn the conditional actual-prime adjacency or infinite renewal into a proved assertion; the earlier wheel coalescence itself already needed none of these auxiliary reads.
