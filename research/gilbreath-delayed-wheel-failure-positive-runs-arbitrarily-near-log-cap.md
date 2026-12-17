# Exact dyadic ramp charge: delayed failure with both residue-run densities and a near-log gap cap

Fix either wheel Q=105 or 1155, and any ε>0. There are composite-bearing continuations keeping the exact prime prefix through 19,999,999 whose first Gilbreath failure can be arbitrarily late, and which jointly satisfy:

1. every later term is coprime to 2Q;
2. a_n=n log n+n log log n+O_(Q,ε)(n);
3. every sufficiently late gap, **including the failure**, is below (1+ε)log n, uniformly over its chosen delay;
4. for every fixed length L, starts of L consecutive candidates all 1 mod 4 and starts all 3 mod 4 both have positive lower density in candidate index, uniformly over the delay.

The density constant depends on ε. This does **not** assert a single model with both positive lower densities and a failing gap asymptotic to log n. It combines [positive run densities at bounded logarithmic gap cost](https://github.com/eliottcassidy2000/math/blob/aae8aa0b8abef47979c575380bce2dc17b43ada3/research/gilbreath-late-wheel-failure-with-positive-mod4-run-densities.md) with [dyadic ramp endpoint control](https://github.com/eliottcassidy2000/math/blob/197ece1c7d0bffa55add67bf73cb66848d33d79c/research/ramanujan-gilbreath-late-wheel-failure-with-asymptotically-sharp-log-gaps.md) via an exact Pascal charge. No statement of prime completeness is made.

## Exact charge of a unit ramp

Use their verified prime-to-plateau seam and binary row depth R=161 or 2249. Schedule a unit ramp of length J with first rising half-gap at address 2^m+R. The first-difference tape has an interval of J ones. At row R, over F₂, its physical-address polynomial is
```
X^(2^m) (1+X)^(R-2) (1+X^J).
```
Indeed the first edge of the indicator interval leaves the reversed partial sums of the row-R−1 binomial coefficients, equal modulo two to binomial(R−2,a); the falling edge is its translate by J. The formula also covers overlapping boundary windows by XOR.

At the old endpoint of half-gap index 2^(m_j+1)−1+R, the row-R last index is all ones in binary. Reversed Pascal then reads, up to reversal of the output indices, exactly the coefficients of the row-R polynomial at X+1: for a physical location t, the retained indices on the reversed edge are the complements of submasks of t. Substituting yields
```
(1+X^(2^m)) X^(R-2) (1+(1+X)^J).
```
The high band starting at 2^m therefore has **exactly W(J)=2^popcount(J)−1 ones**, regardless of R. Choose the first exponent large enough to separate all high bands from each other, the low block, and the original fixed seam after substitution. With constant J the terms outside the disjoint high bands are supported in one fixed finite set. Thus the real driver sum at the selected endpoint is exactly
```
S_j = H_j + j W(J) + O_(Q,J)(1).
```
Here j counts the constant-J ramps since startup, the top half-gap H_j is on the plateau, the other shallower drivers there vanish, and the deep drivers are binary so weight is integer mass. This calculation adds disjoint contributions, not overlapping estimates for the two ramp ends.

## Keep both residue classes and price the pulse

After the initial length-Q ramp, the half-gap is even and a multiple of Q. Choose a fixed J=Q(2^e+2), e≥2. As J≡2 mod 4 its ramp flips the candidate class mod 4, and remains wheel-safe by the quadratic residue check from the verified construction. It starts and ends at 17 mod 2Q, and each plateau has even half-gap. Use the two-term-growth schedule of the cited constructions: for height H_j the exponent is m_j=M+ceil((2H_j−log(2H_j))/log 2). With J fixed the successive exponents are separated by at least two and by at most a fixed constant. Their physical start ratios are thus bounded away from 1 and above. The two-term density and ordinary gap log n+log log n+O_(Q,J)(1) follow as in the cited construction. In the four complete plateaus before any sufficiently late cutoff, each has a fixed positive fraction of all sites before that cutoff; one pulse cannot stop two consecutive intact plateaus on the same side of it from carrying opposite classes. Discard a bounded number of starts at the ends to certify every fixed run length.

For any sufficiently large j, use the first multiple b of Q strictly above S_j+1 as the next half-gap, then resume the unmodified schedule translated by a multiple of 2Q. Causality and the binary seam ensure all earlier leading values were 1. All branches on the pulse subtract and give a leading value above 1. Since ln n is 2H_j+o(H_j) and H_j=jJ+O_(Q,J)(1), the pulse ratio tends to **1+W(J)/J** as the chosen delay grows. The ordinary gaps have ratio 1. Finally W(J)≤255, since each Q has four ones and popcount of a binary sum is subadditive. Choose e so W(J)/J<ε; the strict bound then holds at every sufficiently late index of every sufficiently delayed member of the family.

For example Q=105, J=1050 gives W=15 and pulse ratio 1+1/70. At Q=1155, J=2,367,750 the charge is 63 and the pulse ratio is about 1.00002661. These are ratios in the synthetic model, not estimates of genuine prime gaps.

## Replay of the ramp polynomial, wheel, and charge

```js
const wt=x=>x.toString(2).replace(/0/g,"").length;
const bin=(n,k)=>+(k>=0&&k<=n&&((n&k)===k));
function replay(Q,R,e){
 const J=Q*(2**e+2), m=2**Math.ceil(Math.log2(R+J+1));
 if(e===3){
  let a=new Uint8Array(m+R);a.fill(1,R-1,R-1+J);
  for(let d=0;d<R-1;d++)for(let i=0;i<a.length-d-1;i++)a[i]^=a[i+1];
  for(let i=0;i<m;i++)if(a[i]!==(bin(R-2,i)^bin(R-2,i-J)))throw Error("row R");
 }
 let a=Uint8Array.from({length:m},(_,i)=>bin(R-2,i)^bin(R-2,i-J));
 for(let s=1;s<m;s*=2)for(let i=0;i<m;i++)if(!(i&s))a[i]^=a[i|s];
 const W=a.reduce((x,v)=>x+v,0);
 for(let i=0;i<m;i++){const k=i-(R-2);if(a[i]!==+(k>0&&bin(J,k)))throw Error("translated coefficient");}
 if(W!==(2**wt(J)-1)||J%4!==2)throw Error("charge/flip");
 for(const p of [3,5,7,11])if(Q%p===0)for(let i=0;i<p;i++)if((17+i*(i+1))%p===0)throw Error("wheel");
 return {Q,R,e,J,W,ratio:1+W/J};
}
for(const [Q,R] of [[105,161],[1155,2249]])
 for(const e of [3,6,11]) console.log(replay(Q,R,e));
```
