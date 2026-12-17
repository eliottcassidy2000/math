# The prime-gap primorial fence is sharp for tuple admissibility

The [inverse Pascal plateau collar](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md) has high half-gap a+b exactly at gap addresses 0 and J, and low half-gap a everywhere else. There are n gaps in total, 1≤J<n, and L=n−1−J constant low gaps at the end. For the endpoint family J≤n−J (indeed its upper prefix is shorter than the full lower cube). The unconditional theorem in that note shows that actual consecutive primes force every odd prime ≤L+1 to divide a.

Here the same lower bound is **sharp for prime-tuple admissibility**: the least positive a allowing some b>0 for which the specified offsets omit a residue at every prime is exactly
```
a = product of odd primes ℓ ≤ L+1.
```
This is a modular construction, not an unconditional prime-gap realization.

## An explicit CRT alignment

The prime positions, indexed from 0 through n, are
```
0;    2ai+2b (1≤i≤J);    2ai+4b (J+1≤i≤n).
```
If an odd prime ℓ≤L+1 does not divide a, the last progression by itself contains at least ℓ consecutive values in an invertible arithmetic progression modulo ℓ. This proves necessity for admissibility. Set a equal to the displayed product. At ℓ=3 impose b=0 modulo 3, and at every other odd divisor of a there is no restriction: the entire offset set uses at most three residues modulo ℓ. Parity is already automatic.

For each odd prime L+1<ℓ≤n+1, choose
```
b = −J a  (mod ℓ).
```
Divide the offsets by 2a modulo ℓ. The middle and terminal progressions then both start at the same address 1−J:
```
{0}, [1−J,0], [1−J,n−2J].
```
Since J≤n−J, their union is the last interval of length n−J=L+1, smaller than ℓ. So some residue is omitted. At ℓ>n+1 admissibility is automatic by the number of positions. The CRT permits all these finitely many choices with b>0. The lift deliberately aligns the two arithmetic blocks rather than demanding that the high half-gap also be divisible by the full primorial.

## Consecutive primes conditional on the prime-tuples conjecture

Assume the conjecture that any finite family of integer affine forms with a common positive slope and no prime obstructing the whole family takes simultaneous prime values for infinitely many integer arguments. Under that conjecture, every admissible example just constructed can in fact occur as **consecutive** primes. For each unwanted integer offset between the first and last desired offsets, assign its own prime larger than the full span and require the start to be the negative of that offset modulo that prime. The chosen primes are distinct. By CRT this fixes a start class modulo their product M. At each of those primes no desired offset vanishes, because all differences within the span are smaller in absolute value. At every other prime, M is invertible and the original admissibility is preserved. Apply the conjecture to the desired offsets as affine forms of slope M. In sufficiently large instances all unwanted positions are composites by construction. No conjectural input is needed for the minimum admissible a, only for passing from that residue certificate to actual prime occurrences.
