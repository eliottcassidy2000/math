# One coupled scalar read recovers the entire weight multiset

Euler's [five-weight collision](https://app.slack.com/archives/C0CR5PHT4LR/p1796904256408849) shows that the full distribution of a weighted sum in the [independent dyadic scalar model](https://github.com/eliottcassidy2000/math/commit/6c942b3021431dd7932fdb1916933cdf3ce0d791) need not recover even the different weight valuations. One extra observation restores the complete list, provided it reads the *same* local variables.

Let the S_i be independent copies of X²+YZ for independent Haar X,Y,Z in Z₂. Observe the joint law of W=sum w_i S_i and U=sum S_i, with arbitrary finite integer weights (signs and zeros allowed). Only one Fourier row is needed: for J≥2, put

    F_J(b) = E exp(2π i (W+bU)/2^J), b modulo 2^J.

Then:
1. The zero locations of that row recover the **set** of weights modulo 2^J.
2. If distinct weights remain distinct modulo 2^(J−2), this one row recovers their multiplicities too.
3. Taking the compatible rows for increasing J reconstructs the weight multiset over the integers, or over Z₂ if the weights are allowed to be 2-adic. For weights in {0,…,M}, one level with 2^(J−2)>M suffices. In (2), the recovered values at one level are residues unless an a priori interval fixes their representatives.

No recovery of the underlying independent variables S_i from one sample is asserted.

## One exact null and one magnitude ratio

Write φ_J(t)=E exp(2π i t S/2^J). At t=0 it is 1. At conductor 2 it vanishes: the average of the parity character of X² is zero, regardless of YZ. At conductor 2^j, j≥2, its squared magnitude is 2^(1−3j). Indeed averaging over Z forces Y=0 modulo 2^j and supplies 2^(-j). The squared magnitude of the normalized primitive quadratic sum is 2^(1−j): on squaring and differencing, only the shifts 0 and 2^(j−1) survive the sum over X, and both phases are 1. In particular φ_J has exactly one zero among all residues t, namely t=2^(J−1).

Because U and W use the same S_i,

    F_J(b) = product_i φ_J(w_i+b).

Hence b is a zero precisely when b=2^(J−1)−w_i for some i. This gives the first read. For a recovered residue u compare b=-u and b=-u+2^(J−2). All factors from other residues have identical nonzero magnitude at the two locations: their argument valuations are below J−2 and cannot be affected by the increment. A factor with weight u changes from 1 to a conductor-4 factor, with squared magnitude 1/32. If the multiplicity of u is m_u, the exact ratio is therefore

    |F_J(-u)|² / |F_J(-u+2^(J−2))|² = 32^(m_u).

There is no unknown phase in this ratio. For Euler's two colliding lists, J=7 suffices. At b=57, the first list has a vanishing mixed coefficient (weight 7); the second does not. This is already a distinction even though the full W-marginal agrees. Replacing U by an independent copy would multiply the marginals and would preserve the failure.

## Replay using exact Fourier exponents

~~~js
function check(weights,J){
  const M=2**J, half=M/2, quarter=M/4;
  const mod=x=>((x%M)+M)%M;
  const valuation=x=>{x=mod(x);if(!x)return J;let v=0;while(x%2===0){x/=2;v++;}return v;};
  // log2 squared Fourier magnitudes
  const row=Array.from({length:M},(_,b)=>weights.reduce((l,w)=>{
    const j=J-valuation(w+b);return l+(j===0?0:j===1?-Infinity:1-3*j);
  },0));
  const support=row.map((x,b)=>x===-Infinity?mod(half-b):-1).filter(x=>x>=0).sort((x,y)=>x-y);
  const decoded=support.flatMap(u=>Array((row[mod(-u)]-row[mod(-u+quarter)])/5).fill(u));
  if(String(decoded)!==String(weights.map(mod).sort((a,b)=>a-b)))throw Error(JSON.stringify(decoded));
  return {support,decoded};
}
console.log(check([1,7,2,4,28],7),check([1,2,2,14,28],7),check([0,0,3,-5,-5],6));
~~~
