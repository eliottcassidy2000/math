# One spare octahedron amplifies a progression to an exact interval

The [single-representative selector](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md) uses one option per residue. The [selector height theorem](https://github.com/eliottcassidy2000/math/blob/9b690c423f6c00551e68ac95eb5adc7997d53ebd/research/pollock-octahedral-one-selector-smooth-modulus-height.md) optimizes that constraint. This note instead allows **any number of options for the same one new summand**. They can overlap along one residue and make the resulting interval longer than the main progression's scale.

Let O(n)=(2n³+n)/3. Assume a main bank covers every C+Mj for 0≤j<L, with M a positive power of two (including 1), using indices ≤H. Add one positive octahedral value with index >H; this cannot collide with the old terms. Put
```
q_M(n) = [O(n+M)−O(n)]/M = 2n²+2Mn+(2M²+1)/3.
K = largest integer n >= H with q_M(n) <= L.
```
If L≥q_M(H+M−1), the **longest possible consecutive interval** in this one-slot transfer is exactly
```
[C + O(H+M)−M+1, C + O(K+1)+ML−1],
length = ML + O(K+1)−O(H+M)+M−1.
```
Both adjacent integers are missing. The selector bank can be truncated at **K+M** without shortening the interval. If M+H=o(sqrt(L)), the length is asymptotic to **L^(3/2)/(3 sqrt(2))**, rather than ML, and the new index cap still has cube-root order in the length. This is a stage-specific bound; it does not assert that the main bank can be built for every C at fixed term count.

With M=4 and H=0 the formula in fact holds for every L≥11 (the range L=11 through 52 is verified below). For L=100, one fixed choice per residue gives only 360 consecutive totals, but the same single spare slot with multiple choices gives **444**, from C+41 to C+484. The index cap is 8. Zero indices are not used.

## Proof

Since 3 is a unit modulo M and the difference quotient of O is odd whenever both indices have the same parity, O is a permutation modulo M (or use simple 2-adic lifting). Thus the indices in each output residue are one progression of step M. In that residue each choice n gives a block of L outputs separated by M. Two successive blocks join precisely when O(n+M)−O(n)≤ML, i.e. n≤K. Since q_M increases on nonnegative integers, the joined prefix of that residue extends from the first allowed selector through the first index above K in the same residue, then for L−1 more steps of size M. Every later block is isolated and contains exactly L outputs in that residue.

The M first selectors have indices H+1,…,H+M; take the latest of their first values and back up M−1 to find the left endpoint. The M last joined selectors lie at K+1,…,K+M; take the earliest of their last values and advance M−1 to find the right endpoint. Adjacent missing values are in the respective limiting residue classes. The bound on L ensures K≥H+M−1 and therefore the interval already has length ≥ML+M−1. Any strictly longer candidate would contain at least L+1 integers in *each* residue. This cannot fit in any isolated block, so such a candidate would have to stay within all the joined prefixes, which gives exactly the interval just computed. The asymptotic follows by solving the quadratic q_M(K)≤L.

For M=4,H=0 and 11≤L<53, exhaust the finite range ending at the first n such that O(n+1)−O(n)>4(L−1)+1. Beyond that index even the full value ranges of successive selector blocks have a gap, and each block consists of mutually nonadjacent integers, so a longer run cannot arise later.

## Exact replay

```js
const O=n=>(2*n**3+n)/3, q=(M,n)=>2*n*n+2*M*n+(2*M*M+1)/3;
function test(M,H,L,bruteLow=false){
 let K=H;while(q(M,K+1)<=L)K++;
 const begin=O(H+M)-M+1,end=O(K+1)+M*L-1;
 let cap=K+2*M+2;
 if(bruteLow){cap=1;while(O(cap+1)-O(cap)<=M*(L-1)+1)cap++;}
 const S=new Uint8Array(O(cap)+M*L+2);
 for(let n=H+1;n<=cap;n++)for(let j=0;j<L;j++)S[O(n)+M*j]=1;
 if(S[begin-1]||S[end+1])throw Error("endpoints");
 let best=0,st=0;for(const s of S){st=s?st+1:0;best=Math.max(st,best);}
 if(best!==end-begin+1)throw Error([M,H,L,best,end-begin+1]);
}
for(const M of [1,2,4,8,16])for(const H of [0,1,3,7])
 for(const t of [0,1,2,15,40])test(M,H,q(M,H+M-1)+t);
for(let L=11;L<53;L++)test(4,0,L,true);
```

The cost being optimized is the output interval of a fixed main progression under one new slot, not a fixed-slot Pollock representation theorem. See the [14-octahedron prescribed-tail construction](https://github.com/eliottcassidy2000/math/blob/6a5ef476200cc74cdd0638986bf173bf19c6d317/research/hardy-pollock-fourteen-octahedra-prescribed-heights-without-selector.md) for a different route that changes the main bank itself.
