# Square-polynomial offsets give admissible synchronizers of every even degree

The [quadratic pulse charts](https://github.com/eliottcassidy2000/math/blob/eb96f9314376072919b904b0d2185f5c23a1fe23/research/gauss-gilbreath-dyadic-quadratic-pulse-classification.md) give permanent moving-boundary ones after a short launch. The same mechanism works at **every even degree**. Let Q be any nonconstant polynomial with nonnegative integer coefficients and Q(0)=0. Use offsets

    s_0=0,    s_j=4Q(j)^2+2 for j≥1.

Every finite initial offset set is admissible. Once launched, its moving boundary is constantly one at all steps t≥2 deg Q+1. Thus a sufficiently long realization synchronizes any prescribed finite width and initial height cap, just as the bounded integer 1,2,2,… control does after its own launch. This is a conditional prime-offset route, not a construction of such runs in the anchored prime-2 array.

## Admissibility and the pulse

Parity excludes all odd residues mod 2. Mod 3 the marks lie in {0,2}, because 4Q(j)^2+2 is either 2 or 0. At every p≥5, the polynomial marks lie in a translate of the square values, of size at most (p+1)/2, and adding s_0 uses at most one further residue. This is still less than p. No assumption on whether Q is a permutation modulo p is needed.

Put F(j)=2Q(j)^2 and d=deg F. The unperturbed half-gap word is h_j=F(j+1)−F(j) for j≥0. Our actual half-gap word replaces only h_0 by h_0+1. At each row r<d the unperturbed signed differences Δ^r h_j are positive even integers: some coefficient of degree d is positive, and Δ^(r+1) j^d is positive at j≥0 for r+1≤d. To see positivity expand (j+u_1+…+u_(r+1))^d and take the alternating sum over u_i∈{0,1}; the surviving multinomial terms use every u_i. Therefore through row d−1 the perturbation changes only its first entry, by (−1)^r, and every difference taken while the unperturbed row is still positive keeps its sign. In row d the unperturbed word is zero. The perturbation leaves precisely (1,0,0,…), and that word is fixed by the absolute-difference update. Its first entry at each subsequent depth is the constant-one boundary in moving coordinates.

The finite initial t≤d boundary values may be larger; let K be their maximum and the original cap, enlarged to at least 2. The old moving strip stays capped by K until the constant-one part begins. The [linear moving-strip cooling bound](https://github.com/eliottcassidy2000/math/blob/48ccec2cdab1b20330ab2e31fdcdfdc682596d7c/research/erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) then gives n(K−1) further ones for width n. Same-parity states agree once the strip is binary. The higher degree gives control of the launch shape, not a cheaper worst-case deadline.

For Q(j)=j^k the first raw offsets are 0,6,4·2^(2k)+2,… . An exact sieve of consecutive primes ending at or below 10^7 found maximum matching lengths 4,2,1,1 gaps at d=2,4,6,8 respectively, with first starts 1,286,381; 156,151; 23; 23. In these finite tests only d=2 reaches its sustained pulse row. Arbitrarily long literal runs of each fixed chart would follow from the full prime-tuple conjecture with interlopers preblocked by fresh primes; no unconditional result supplying those full offset lists or their incoming anchored state is claimed.

```js
const X=10000000,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){P.push(p);if(p*p<=X)for(let j=p*p;j<=X;j+=p)A[j]=1;}
for(let d of [2,4,6,8]){
 const S=[0];for(let j=1;4*j**d+2<=X;j++)S.push(4*j**d+2);
 let best=0,start=null;
 for(let i=0;i<P.length;i++){
  let j=1;while(i+j<P.length&&j<S.length&&P[i+j]-P[i]===S[j])j++;
  if(j-1>best){best=j-1;start=P[i];}
 }
 console.log({d,best,start});
}
```
