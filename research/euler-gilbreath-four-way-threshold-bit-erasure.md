# Threshold-based Gilbreath startup through row 86 with one redundant pair of color bits

Combine the [seven-row reset at depth 86](https://github.com/eliottcassidy2000/math/blob/e3e5570477f7b095e79e3088212fcefa548b5db6/research/hadamard-gilbreath-seven-rows-threshold-depth86.md) with the [one-bit startup schedule](https://github.com/eliottcassidy2000/math/blob/ce6889f08048aa20d7b643aadf6b96a5d922bf8a/research/euler-gilbreath-upper-threshold-one-row-seven-bit.md). The latter was tested through row 83. **All four** of its choices still work through row 86 with the first six off-wall color rows and the same threshold at cut five. Therefore any distinct pair of those four bits tolerates one flagged erasure in this *startup packet*: use either surviving bit. Two transmissions are necessary for this robustness if exactly the six rows and threshold are kept, since the six-row startup fails without an extra read. The global reset verifier still uses the separate seven-row bank; this is not a claim that the entire panel certificate needs only six rows and two bits, and the erasure may not hit the threshold or supplied six rows.

Exact replay: in the [original threshold note](https://github.com/eliottcassidy2000/math/blob/d7d9408cbfc2f941c2c34be798e714842774d9de/research/hadamard-gilbreath-one-upper-bit-no-primality.md) keep primePanel, actual, step, and sparse, with global D=86. In sparse set last=5 and reject a candidate when n===5 and p2>=32. Replace its color check by
~~~js
if(f.some((v,j)=>j&&n!==j+1&&((v^data[j])&read(n,j))))continue;
~~~
and test these calls:
~~~js
const read=(n,j,t,b)=>j<=6?7:n===t&&j===7?b:0;
for(const t of [33,36])for(const b of [2,4]){
 if(sparse(87,(n,j)=>read(n,j,t,b),{},true,86).bad)throw Error([t,b]);
}
~~~
The established six-row splice provides the lower bound when both extra bits are absent. This finite result uses source residues, positivity and cap 36 and does not derive a prime-gap law.