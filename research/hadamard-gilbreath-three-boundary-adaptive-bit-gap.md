# Three marked Gilbreath boundary cells need three adaptive bit positions

Extend [the two-mark precision calculation](https://github.com/eliottcassidy2000/math/blob/9f4225443eee9e3a35645ae9c52581579bb766e8/research/cauchy-gilbreath-two-marked-boundary-sharp-digit-loss.md). A bounded row begins with named strict marks and thereafter uses only 0 and C. The order starts at the boundary and goes inward. At every step the decoder has the exact previous outer driver prefix. Ask how many individual binary digits, with adaptive choice of digit position, always suffice to identify the next outer driver. These are digits of that next driver, not arbitrary predicates or separate interior reads.

* For an odd cap and **any number of marks**, one parity bit per new driver suffices. In fact, the depth-r edge parity is the lower triangular Pascal transform of raw parities through position r, with diagonal 1. Invert it online to get the new source parity; because C is odd, this identifies the new extremal source as 0 or C. With the original marked magnitudes retained, replay the exact differences. For depths whose last source is still in the prescribed mark list, no query is needed.
* For two marks, even caps still need at most one *chosen* digit: the two possible next magnitudes from a known current state can be separated at any digit where they disagree. This is different from reading every digit up to the needed modulus.
* For three marks and arbitrary even caps, **three chosen digit reads suffice, and three are necessary in the worst case**. If arbitrary yes/no questions about the next magnitude are permitted instead, the sharp worst-case budget is two.

## Three-mark upper bound

Write x_t,y_t,z_t for the edge states after removing respectively zero, one, and two outer marks. Then x_(t+1)=|x_t-y_t|, y_t=|y_(t-1)-z_(t-1)|, and z_(t-1) is one of the innermost mark u and C-u by the one-mark reflection. The known consecutive outer drivers x_(t-1),x_t give at most two possible y_(t-1), namely the nonnegative possibilities from x_(t-1)±x_t. Two choices for z_(t-1) then give at most four possible next drivers. For t=0 the first step is prescribed. Any set of at most four distinct integers can be resolved by at most three adaptively chosen digits (pick a nonconstant digit, then recurse), or by at most two unrestricted binary questions. Checking reachable states can only reduce the count.

## Exact cap-16 obstruction

Start with marks (1,1,5) and append one of the following extreme words, with 0 encoding source 0 and 1 encoding source 16. Direct absolute differences give the same eleven-entry outer prefix
```
1,0,4,3,7,2,2,9,3,2,2
```
in every case. The next driver is:
```
011011000  -> 1
011011100  -> 3
011011001  -> 5
011011101  -> 9
```
The candidates are a common low bit and up to one of three other bits. Every nonconstant digit separates exactly one candidate from the other three. Thus a first useful digit can leave a three-way branch, and two total digits cannot work even with feedback and an exact history. On the other hand the two unrestricted questions can first create a 2-versus-2 split. All four completions use the identical marked row start and cap. Exact replay enumerated every one of the 512 length-nine extreme continuations and found exactly these four with that prefix.

This is a bounded local source model. It neither supplies the cap for the actual prime triangle nor proves the required leading-wall renewal.
