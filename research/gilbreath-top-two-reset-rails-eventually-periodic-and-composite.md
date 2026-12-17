# Every complete top-two reset rail eventually goes periodic, and cannot stay prime

In the [top-two append model](https://github.com/eliottcassidy2000/math/blob/323c745f85295c4246d05111042bf3d74f791ba4/research/gilbreath-upper-reset-append-pascal-slack-dynamics.md), write T for selecting S+1 and L for selecting S−1. Only keep strict appends for which the *whole* reset interval remains complete, not merely the apex equal to 1. Write x=(x_0,…,x_(m−1)) for the even drivers divided by 2 in wall-outward order. Completeness says x_i ≤ 1+sum_{j<i}x_j. The update is x'_i=e+sum_{j<i}x_j, where e=1 for T and 0 for L, and the endpoint increases by 2(e+sum x).

**Two forbidden words force the dynamics.** The last k choices determine the first k entries independently of the old edge (at least those entries exist). TTL produces (0,1,3) at the start, so it is forbidden. Thus two consecutive T's force T forever. Any T with nonempty preceding edge produces first entries 1,b with b≥1. Two following L's would give (0,0,1,2+b) at the start, also forbidden. So once the edge is nonempty, any T must be followed either by an endless T tail or by alternating T,L until such a tail. An infinite sequence with no more T's has an all-L tail. Every infinite complete run is therefore eventually one of three types: all T, all L, or alternating.

**All-L case.** A strictly increasing all-L tail has a nonzero old driver. Its first nonzero entry is 1 by completeness. If that entry is not last, the next entry grows by 1 per iteration in the shifted coordinates, with bound 2 under completeness. Thus in an infinite all-L tail the initial edge has a single 1 at its last index. The endpoints form p,p+2,p+4,… and hit composites repeatedly.

**Alternating case and its modular obstruction.** Start immediately after a lower move, with length m≥1 and endpoint p. For a reference edge y=(0,1,2,4,…,2^(m−2)), truncated to length m and y=(0) if m=1, the paired update T,L preserves this form as the length grows. Its total endpoint increment after even t is 2^m(2^t−1). Let a_i=x_i−y_i. Along the identical choice schedule, the driver difference evolves by strict prefix sums, since the additive controls cancel. Iteration and two hockey-stick sums give the exact endpoint
`p_t = p + 2^m(2^t−1) + 2 Σ_(i=0)^(m−1) a_i binom(m+t−i−1,m−i)`
for every even t. If p is prime, choose v with p^v>m. For positive t divisible by (p−1)p^v, the exponential term is zero mod p. Each binomial vanishes by Lucas: its upper index has low base-p block m−i−1, smaller than its lower index m−i. Hence later endpoints divisible by p recur infinitely often. From the seed (2,3), the alternating route begins 2,3,5,7,11,19,35,…; after 2j choices the endpoint is 4^j+3 for j≥1.

The all-T case is already excluded as an infinite prime route by [the Fermat-rail endpoint formula](https://github.com/eliottcassidy2000/math/blob/b89f2d716ac9724100114a019500e7e29ade3f49/research/ramanujan-gilbreath-top-reset-pascal-fermat-rail.md). Together the three cases rule out *any infinite prime tape* keeping a complete interval while always choosing one of the two top appends. This is not a barrier to the true wall, which can choose lower interior endpoints. It identifies the needed new branch in the reset approach.

```js
const B=(n,k)=>{if(n<k)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
const step=(x,e)=>{let z=BigInt(e);return [z,...x.map(a=>z+=a)];};
for(let m=1;m<8;m++){
  const ref=Array.from({length:m},(_,j)=>j?1n<<BigInt(j-1):0n);
  const x0=ref.map((a,j)=>a/2n+BigInt(j%3));
  let x=x0,p=23n;
  for(let k=0;k<16;k++){
    const e=1-k%2;p+=2n*x.reduce((u,v)=>u+v,BigInt(e));x=step(x,e);
    let t=k+1;
    if(!(t%2)){
      const y=23n+(1n<<BigInt(m))*((1n<<BigInt(t))-1n)
        +2n*x0.reduce((u,v,i)=>u+(v-ref[i])*B(m+t-i-1,m-i),0n);
      if(p!==y)throw Error("alternating formula");
    }
  }
}
```
