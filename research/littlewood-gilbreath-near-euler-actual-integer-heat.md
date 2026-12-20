# One-defect Euler windows can stay hot to the integer apex

The [32-step, eight-lane prime Euler sieve](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) sees 62 windows with exactly one missing observation label in the consecutive odd primes through 100,000,000. Pass each 40-prime window's 39 half-gaps through ordinary iterated absolute differences (half-gap row is depth zero). Two of those windows still have apex 2, i.e. 4 in original units:

| Start | End | Missing label | Repeated label | Last five integer rows |
|---:|---:|---:|---:|---|
| 35,793,893 | 35,794,631 | 16 | 14 | [3,0,0,0,1]; [3,0,0,1]; [3,0,1]; [3,1]; [2] |
| 52,867,469 | 52,868,197 | 0 | 16 | [1,1,1,1,3]; [0,0,0,2]; [0,0,2]; [0,2]; [2] |

The first keeps a hot left extreme; the second generates a hot right extreme before the last three reductions. All four exact Euler windows in the same sieve, which overlap near 75,340,487, cool to the binary alphabet at depth 17 and have apex zero. This is a positive example of a split worth testing, not evidence that exact Euler coverage forces cooling. In particular none of these local windows starts at prime 2, so an apex of 2 here is **not** a Gilbreath counterexample.

The upper claim is conditional on the numerical range and follows by appending the following to the linked sieve: inside the `distinct===L-1` branch take `d=P.slice(i+1,i+L+n).map((p,j)=>(p-P[i+j])/2)`, and reduce by `d=d.slice(1).map((v,j)=>Math.abs(v-d[j]))` until it has length one. For an independent small-certificate check, trial divide every odd integer between the endpoints inclusive (up to its square root), retaining exactly the consecutive primes. Form the terminal labels by the linked rule.
