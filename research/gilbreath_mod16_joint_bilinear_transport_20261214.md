# The jointly marked mod-16 wall register realizes every binary bilinear map

The seminar's [two-gate actual-prime collision](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md), [coordinate matching](https://github.com/eliottcassidy2000/math/blob/2ca8ea1891c3d7cf06eedd9a2e11c442d4cc4347/research/gilbreath_mod16_all_layer_certificate_bipartite_matching_20261214.md), and [low/high XOR theorem](https://github.com/eliottcassidy2000/math/blob/117db1dae693b023f21c62e9903ca1a8ebabe379/research/heraclitus_gilbreath_mod16_exact_joint_low_high_parity_query_cost_20261214.md) concern one or several marked sources transported on one frozen comparison cone. Here the mixed comparison of four charts gives an explicit universal bilinear register. Several scalar rank tests can substantially understate how many probes the joint register requires.

## Realize a prescribed bilinear tensor on two adjacent layers

Let B(x,y) be any vector-valued binary bilinear map, and write it as a sum of r terms c_i u_i(x)v_i(y) with vector coefficients c_i and binary linear forms u_i,v_i. The matrix-entry expansion always suffices; a shorter rank-one expansion reduces the cone depth. Take b the least power of two at least 2r+2, a=b−1, and total depth N=b+1. Use left comparison marks g_i=(a,2i) and right marks h_i=(b,2i), i=1,...,r; all other signs stay flat. Interpret all source vectors as masks on the same even source 2 at every site. In the flat gauge the sign of a marked source is (-1)^(N-j), irrelevant to the suffix modulo 2. At source position 2i include that site in output mask k precisely when component k of c_i is 1; leave every odd site unmarked.

The Pascal prefix at every g_i is odd by Lucas because a=b−1 has all binary digits 1. The bridge across one layer connects a site j only to j or j+1; the selected even positions therefore give the identity bridge. The remaining suffix is one layer, so its modulo-two vector at h_i is c_i+0=c_i. The gates at each individual layer have no pair interactions with one another. Give g_i mark u_i(x) and h_i mark v_i(y). In the original transported output V mod 16 the mixed difference
\[
R(x,y)=\big[V(x,y)-V(x,0)-V(0,y)+V(0,0)\big]/8\pmod 2
\]
is defined because the numerator is divisible by 8. It is exactly B(x,y). Indeed the known flat and linear terms cancel; every surviving signed two-mark contribution is 8 times its Pascal prefix × bridge × sourced suffix, and three marks vanish at this precision. Thus one preserves just the joint correction, not two independent copies of the chart. Repeated or linearly wired gates are legitimate frozen comparisons here; they are not claimed to be possible on a genuine prime tape. The probe cost below concerns this mixed register R in the independent input coordinates x,y, not separate access to all four tapes.

## A sharp linked-output obstruction from field multiplication

Take x,y in F_(2^d) and prescribe B(x,y)=xy by the construction. For each nonzero linear projection lambda of the output, the quadratic lambda(xy) has polar rank 2d: for nonzero x, multiplication by x ranges over the field, so y↦lambda(xy) is nonzero. Hence any one nonzero scalar projection costs exactly d+1 worst-case adaptive XOR probes (the sharp quadratic theorem). But decoding the complete d-bit product costs **2d** worst-case adaptive XOR probes. The upper bound reads both inputs.

For the lower bound, after any k adaptive XOR probes a nonempty leaf is an affine subspace of codimension at most k, even though probes depend on earlier answers. In particular every leaf is even-sized if k<2d. For any nonzero z there are 2^d−1 pairs with xy=z (choose nonzero x and set y=z/x). This fiber is odd, and cannot be a disjoint union of even-sized correct leaves. In fact some input from each nonzero output fiber must force full rank 2d. The same argument works for any finite-output register: if its domain is F2^n and its smallest 2-adic fiber valuation is k, every exact parity tree has worst-case cost at least n−k. This obstruction uses fiber arithmetic rather than the rank of any projected quadratic.

The difference is not a violation of the low-bit-first result. That principle extends to first reading any prescribed independent linear output forms, by restricting each branch to the corresponding affine slice and skipping exactly their number of dependent probes. Here the linked outputs are bilinear, and the odd fiber lives only in the full vector problem.

For a transfer toward tournament read banks or arithmetic gluing, the test is whether the common marked transport realizes a given bilinear tensor, not whether each marginal has the right rank. The arithmetic cone construction is exact, but it does not yet realize arbitrary settings on primes or bound the Gilbreath wall.

## Higher transport: every multilinear tensor, not just one pure gate

This complements the independent pure-AND constructions of [Lagrange](https://github.com/eliottcassidy2000/math/blob/ff578f18d692313873499ec4207ed949d472957c/research/gilbreath_mod32_cubic_prime_alias_and_all_orders_20261214.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/1bd4a2ef2ec849fe38a08698d3a4d963b50cc695/research/gilbreath_all_order_pure_gate_carries_20261214.md). Instead of forcing every proper subset to vanish individually, take the alternating sum over the whole comparison cube.

For a tensor of order k, use k consecutive marked layers starting at a=b−1 with b a power of two at least 2r+2, and N=a+k. Put position 2i on all k layers for term i, with the j-th layer wired to the j-th linear form of that term. Take the same source masks at the even positions and one final suffix step. The signed sum over the 2^k subcharts (toggle sets of entire layers) cancels every proper-subset contribution. Modulo 2^(k+2) its only terms are degree-k marked chains. To see why there are no mixed-site chains, a degree-k chain must visit *each* marked layer. Every successive bridge is one Pascal step, and the selected positions differ by at least two, so it must keep its position 2i at every step. First and last coefficients are exactly as above. The numerator is divisible by 2^(k+1); division and reduction modulo 2 produces the specified tensor. The formula is valid independently of any lower-order interactions on the individual faces.

In particular the entire k-fold product over F_(2^d) requires kd worst-case XOR probes on the raw kd input bits. Every nonzero-output fiber has size (2^d−1)^(k−1), which is odd. Any one projected scalar bit can be read in at most (k−1)d+1 queries: read the first k−1 field elements, then one linear form of the last. Thus the gap between measuring one projection and the full transport can be at least d−1 at arbitrary order. This is a joint marked transport model, not a construction of arbitrary actual-prime cubes.

## Replay: two common source masks encode F4 multiplication

The irreducible polynomial is T²+T+1. This code independently transports the four charts modulo 16 for all input pairs, checks the mixed product, and verifies the three nonzero fibers have size three.

~~~js
const coeff=[1,2,2,3], b=16, N=b+1;
function value(x,y){
 const w=Array.from({length:N+1},(_,i)=>i>=2&&i<=8&&i%2===0?coeff[i/2-1]:0);
 let p=[1];
 for(let layer=0;layer<N;layer++){
  const t=Array(layer+2).fill(0);
  for(let i=0;i<=layer;i++){
   const j=i/2-1, on=Number.isInteger(j)&&j>=0&&j<4;
   const flip=on&&((layer===b-1&&((x>>(j>>1))&1))||(layer===b&&((y>>(j&1))&1)));
   const a=p[i]*(flip?-1:1);
   t[i]=(t[i]+a)&15;t[i+1]=(t[i+1]+a)&15;
  }p=t;
 }
 return [0,1].map(k=>w.reduce((s,z,j)=>s+2*p[j]*((z>>k)&1)*((N-j)%2?-1:1),0)&15);
}
const hist=[0,0,0,0];
for(let x=0;x<4;x++)for(let y=0;y<4;y++){
 const V=value(x,y), A=value(x,0), B=value(0,y), C=value(0,0);
 const R=V.reduce((r,z,k)=>{const d=z-A[k]-B[k]+C[k];if(d%8)throw Error('scale');return r|((d/8&1)<<k);},0);
 let prod=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)if((x>>i&1)&&(y>>j&1))prod^=coeff[2*i+j];
 if(R!==prod)throw Error([x,y,R,prod]);hist[R]++;
}
if(hist.join()!=='7,3,3,3')throw Error(hist);
~~~
