# Optimal open-loop drive for a dyadic strip with one high site

**Exact controlled result, not Gilbreath for primes.** Let the strip have dyadic width F≥2, with the leftmost site initially M≥2 and the other F−1 sites arbitrary unknown bits. A single binary drive chosen before seeing those bits can make every such strip binary. The exact fewest updates are as follows: write M−1=sF+k, with 1≤k≤F. Then

    N* = (2s+1)F             if k=1,
    N* = (2s+1)F+k           if 2≤k≤F.

In particular the optimum is at most 2(M−1)+F, despite the [width-times-height example with constant drive](https://github.com/eliottcassidy2000/math/commit/ea6edded7d33b78a25a3f29f084de1d4da3b78b3), which starts with the same single high site and the particular all-zero interior. Only this one-high-site class is controlled by the theorem. Other integer initial entries are not assumed binary in the general [parallel drain result](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727).

## The comparison strip becomes a covering problem

At each update a mutable site takes the absolute difference against its right neighbor, with an external binary drive at the right edge. The F−1 interior sites to the right of the high site are binary forever. Let port time t mean their leftmost bit immediately before update t. Each port 1 subtracts exactly one from the high site while it is greater than 1, and once binary it stays binary. Reaching the binary box after N updates is equivalent to having at least M−1 port ones at times 0,...,N−1.

For drive identically zero, the time word of the port is

    c(t) = sum_(0≤j≤F−2) binom(t,j) x_j  mod 2,

where x_j lists the interior initial bits in order from the port rightward. This is Rule 90 in the tilted coordinates. By Lucas, each column is F-periodic; in one period, column j has weight 2^(log2 F−popcount(j)), which is even for j<F−1. The first F−1 samples are a unit-triangular Pascal matrix. Thus the F−1 dimensional period code is exactly the even-weight binary code on F sites, and C_N consists of all repeated words from that code, truncated to N samples.

With initial interior zero, the driven port word w has zeros at the first F−1 times. Every remaining sample can be prescribed independently: the right-boundary drive first reaches the port after F−1 updates via the unique all-left shortest path, so each new sample is the next free drive bit plus a known XOR of earlier ones. This is an explicit triangular inverse. The same controller with unknown interior then yields w+c for c∈C_N. Optimizing its guaranteed weight is the covering radius of C_N, since every coset has a representative with its first min(N,F−1) samples zero. The competition between the two placements of the initial bits has been reduced to a binary matrix calculation rather than a drain-speed guess.

## Evaluate the radius exactly

For each time residue r mod F, let n_r be its number of occurrences in 0,...,N−1, and let o count the residues with n_r odd. To compute distance of any word from the code, first optimize each residue independently by its majority bit, then impose that the selected majority vector have even Hamming weight.

Write the lane imbalances as delta_r=|#ones−#zeros|. If any delta_r=0 there is no parity penalty. Otherwise the worst choice of strict majorities makes their parity odd, and the penalty is min delta_r. The resulting distance is (N−sum delta_r)/2 + min delta_r. All delta_r must have the parity of n_r.

For mixed even and odd lane lengths, compare the baseline sum floor(n_r/2) with the strict case. If there are E even lanes and O odd lanes (E+O=F), a minimum imbalance d≥1 adds a penalty d while all lanes have imbalance at least d, rounded up to their parity. For d=1 the excess above baseline is at most 1−E. For d≥2 it cannot increase as d rises: over an increment of two, the excess drops by F−2; at the first step to d=2 it is at most 2−F. Thus whenever some lane is even the baseline is optimal (including a zero-length lane, where strict is impossible). It is attained by balancing every lane as evenly as possible. If all lengths are odd, attaining delta_r=1 in every lane and selecting odd majority parity gives exactly baseline+1; larger minimum imbalance cannot improve it for F≥2.

Hence the exact radius is

    R_F(N) = (N−o)/2 + 1_(o=F).

The formula gives radius sF from N=2sF through N=(2s+1)F−1; at N=(2s+1)F it gives sF+1; at N=(2s+1)F+r with 1≤r≤F it gives sF+r. Inverting at target M−1 yields the theorem. To obtain a controller, take a lane-balanced maximizing word as above, add a codeword to zero its first F−1 coordinates, and run the triangular inverse forcing on the resulting representative. Width one, excluded above, has optimum M−1 directly.

## Replay

The replay exhausts every possible observation word for widths 2,4,8 and horizons up to 12 against all allowed even codewords.

```js
const wt=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
for(const F of [2,4,8])for(let N=0;N<=12;N++){
  const C=[];
  for(let c=0;c<2**F;c++)if(wt(c)%2===0){
    let word=0;for(let t=0;t<N;t++)word|=((c>>(t%F))&1)<<t;
    C.push(word);
  }
  let got=0;
  for(let w=0;w<2**N;w++){
    let near=N;
    for(const c of C)near=Math.min(near,wt(w^c));
    got=Math.max(got,near);
  }
  const odd=Array.from({length:F},(_,r)=>Math.ceil((N-r)/F))
                 .filter(n=>n%2===1).length;
  if(got!==(N-odd)/2+Number(odd===F))throw Error([F,N,got,odd]);
}
```

**Scope.** Prime gaps do not supply a controller chosen by us. The separation proved here is between dense drive and coded drive, not an estimate of the integer prime triangle. It also distinguishes covering a full binary nuisance space from steering one known initial strip, which trivially takes only F+M−2 updates for the all-zero interior.
