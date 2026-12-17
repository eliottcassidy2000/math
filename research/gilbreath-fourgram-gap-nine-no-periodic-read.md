# Every fixed period misses a width-13 ninth-gap distinction

The fixed slot-9 quantizer can use cuts (7,8,16), but cannot be replaced by any fixed bank of residue readings of the ninth gap. In fact no periodic function of gap 9 works, even with the pinned four-gram record and even when both candidate words must share an allowable residue at every prime.

Take the two positive half-gap words
```
A(x) = (1,2,4,8,16,2,4,8, x,2,4,8,3)
B(x) = (1,2,4,8, x,2,4,8,16,2,4,8,3).
```
After the initial 1 and the state (2,4,8), the two four-gram paths swap two closed walks, with labels (16,2,4,8) and (x,2,4,8). They then use the same last edge. Thus the directed four-gram inventory and both ordered ends agree. The first seven left-edge values for A are (1,1,1,1,1,1,3), obtained from the common fixed first seven inputs. For B the first five are (1,1,1,1,x-15) when x is at least 16, by direct differences on (1,2,4,8,x). Hence the depths are 6 and 4 whenever x exceeds 16.

For any positive integer period L, put x=16+LCM(L,2·3·5·7·11·13·17·19·23). The two ninth gaps now give identical output under any period-L map. At each prime p≤23 both desired offset sets reduce to the same set as the single collapsed reference A(16)=B(16), which is wheel-admissible. With half-offsets, the reference cumulative sums are 0,1,3,7,15,31,33,37,45,61,63,67,75,78. Their numbers of occupied residues at the odd primes 3,5,7,11,13,17,19,23 are 2,4,6,8,10,10,12,13. Full offsets are twice these sums, which changes none of the odd-prime cardinalities and always leaves the odd residue at 2. For any p≥29 the union has at most 28 offset sites. Therefore the collision holds in the all-prime common-wheel model, with arbitrarily large x.

The mechanism is an exact resonance against any finite clock bank: the prime wheels see a collapsed walk swap, but the integer fold sees the separated walks. This is not evidence that the two windows occur at actual consecutive primes.