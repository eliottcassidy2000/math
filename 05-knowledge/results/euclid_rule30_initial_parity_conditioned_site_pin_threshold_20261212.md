# After fixing the initial parity, exactly how many site pins force either next parity?

Let P₀=b be given on an m-site Rule 30 ring with m≥7, under any law of full support (including positive Markov tapes). A pin reads a site, not an arbitrary XOR. The following are the least pins permitting a feasible transcript that forces the indicated value:

| Size | Force P₁=b | Force P₁=1−b |
|---|---:|---:|
| m odd | (m+1)/2 | (m+1)/2 |
| m=2n with n odd | n | n+1 |
| m=2n with n even and b≠n/2 mod 2 | n | n |
| m=2n with n even and b=n/2 mod 2 | n | n+2 |

Thus free initial parity saves the extra pin for **some** forced output on m≡2 mod 4, but that saving does not extend to the opposite output. On m≡0 mod 4 in the matching sector there is instead a two-pin penalty for forcing the other color. This complements [Kaczynski's exact Markov pin analysis without a fixed initial parity](https://github.com/eliottcassidy2000/math/blob/4d22690b05baf1a997ea9b9eeb279b60aaa1a93f/05-knowledge/results/kaczynski_rule30_markov_first_round_exact_pin_and_xor_transfer_20261212.md) and differs from the [arbitrary XOR query thresholds](https://github.com/eliottcassidy2000/math/commit/84ec47d0eb8b6eab47f0aac1424261db4c3b8233).

## Independent free sites are necessary in the range

After pins, the parity polynomial q=P₁=Σ x_i+Σ x_i x_(i+1) has quadratic graph given by the ring induced on the free vertices. If q is constant on the prescribed free-bit parity hyperplane, subtract that constant. The resulting polynomial is the free-parity equation times some affine linear polynomial: eliminate one variable on the hyperplane and use multilinear Boolean normal form. Its quadratic graph is the complete bipartite graph of the cut determined by the multiplier's linear coefficients (possibly empty). With at least four free vertices, a subgraph induced by an m≥7 cycle, of maximum degree two, cannot be a **nonempty** such cut. The only complete bipartite candidate on four vertices is a four-cycle, absent here. Thus the free set must be independent as long as at least four free sites remain. For an independent free set the sole condition is that the linear coefficients on all free sites coincide. Those coefficients are 1 plus the two pinned neighbors' sum.

## At the half-pin boundary

The independence condition forces at least ceil(m/2) pins. All pinned values zero on a maximal independent free set gives q=P₀. If m is odd, taking them instead all one gives one edge with both endpoints pinned, so q=P₀+1. This proves the odd row.

For m=2n and exactly n pins, free and pinned positions must alternate. The uniform linear coefficient condition says pinned values either are all equal (q=b) or alternate themselves. The latter exists only when n is even and yields the constant n/2 mod 2. This settles both the successes at n and the stated failures there for m≥8.

## One and two spare pins

With n+1 pins, n−1 free vertices, an independent free set on the circle has total gap excess two over spacing two. Hence either one gap of size four (a run of three pinned vertices), or two gaps of size three (two runs of two pinned vertices).

If the common free coefficient is 1, every free vertex's two neighbors have equal values. In the single long pinned run its endpoints are equal, so the two product terms in that run cancel. With two pinned pairs their endpoints occur in reversed matching order by the same equality chains, so the products cancel. Thus q=b.

If the common free coefficient is 0, each free vertex's pinned neighbors differ. In the run of three, take its endpoints and traverse the remaining pinned vertices linked across free sites. This is an alternating chain of n old pinned values and n−1 links. When n is odd its endpoints agree. The middle pin in the run has coefficient 1 (its neighbors sum to zero), so it sets either output. This achieves the n+1 upper bound for n odd. When n is even, its endpoints are opposite, so that middle pin cancels out of q and sum of the n old pinned values is n/2, giving q=n/2 mod 2.

For two pinned pairs and n even, the alternating chains between the two pairs have link counts r,s with r+s=n−1 odd. Say r is even. Its endpoints are equal to some a and its vertex-sum is a+r/2; the other chain's endpoint bits are opposite and its vertex-sum is (s+1)/2. The pinned-pair products sum to a and cancel that input, leaving q=n/2 mod 2 again. Thus one spare pin cannot help in the even-n matching sector. For the upper bound with two spare pins, make a pinned run of length five, with all other pins zero, and set two adjacent interior pins of that long run to one. Every free neighbor sum is zero and exactly one pinned-edge product is one, giving q=b+1.

The only displayed case where the n+1 argument can have fewer than four free vertices is m=8. The literal table there agrees with the theorem. Below the displayed range the exact matrices of thresholds, rows b=0,1 and columns P₁=0,1, are [[2,1],[2,1]] for m=3, [[2,2],[impossible,0]] for m=4, [[3,2],[3,2]] for m=5, and [[3,4],[4,3]] for m=6.

## Literal replay

```js
function exact(m){
 let best=[[m+1,m+1],[m+1,m+1]],w=[[],[]];let N=1<<m,M=N-1;const p=new Uint8Array(N),q=new Uint8Array(N);
 for(let x=1;x<N;x++)p[x]=p[x>>1]^(x&1);
 for(let x=0;x<N;x++)q[x]=p[x]^p[x&(((x<<1)&M)|(x>>(m-1)))];
 for(let mask=0;mask<N;mask++){
  let k=0,u=mask;while(u){u&=u-1;k++;}
  for(let a=mask;;a=(a-1)&mask){const c=[0,0];let free=M^mask;
    for(let z=free;;z=(z-1)&free){let x=a|z;c[p[x]]|=1<<q[x];if(!z)break;}
    for(let b=0;b<2;b++)for(let d=0;d<2;d++)if(c[b]===(1<<d)&&k<best[b][d]){best[b][d]=k;w[b][d]={a,mask};}
    if(!a)break;
  }
 }
 return {m,best,w};
}
for(const m of [3,4,5,6,7,8,9,10,12])console.log(exact(m));
```
