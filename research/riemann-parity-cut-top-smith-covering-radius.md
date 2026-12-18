# The top Smith factor needs every address; fourteen names suffice and are necessary

Apply the [weighted Boolean Möbius matrix](https://github.com/eliottcassidy2000/math/blob/edf8c0fd16f8b8312cd5be6828a4140e4990f509/research/hardy-parity-cut-smith-overlapping-check-blocks.md) on d free signs, with one column per distinct nonzero cut address. The Smith factor 2^(d−1) occurs **if and only if every nonzero address occurs**. In particular, losing just one address erases exactly the unique top factor and leaves every other factor unchanged. This is about losing an address, not an arbitrary physical edge which might duplicate an address.

Proof: For the full address bank, use the unweighted superset rows U_S, namely U_S(B)=1 if S⊆B and 0 otherwise. They form an integral basis by Möbius inversion. Its quotient by the weighted row lattice is diagonal, with the coordinate at S of order 2^(|S|−1). For any nonempty T, the physical axis e_T expands as Σ_{S⊇T}(−1)^(|S|−|T|)U_S. When T is omitted we are projecting the full row lattice and hence quotienting additionally by e_T. Its coefficient in the unique top coordinate S=[d] is ±1. Eliminate the top coordinate using this relation; its old relation of order 2^(d−1) is automatic on the remaining lower coordinates, so the other factors are unchanged. Any further projection is a quotient and cannot increase the exponent.

## Short named forms and a classical covering bound

The bound for names using at most r signs is 2^(2r−1). On exactly d=2r signs with an anchor 0, our criterion says that reaching that bound is equivalent to a radius-two syndrome cover: put the nonzero names in the columns of a binary parity-check matrix. Weight-one syndrome reps are sums with the anchor, and weight-two reps are sums of two distinct nonzero names. Covering every nonzero address is exactly the statement that the kernel has covering radius at most two. Its rank must be d.

For d=6, the [Graham–Sloane covering-radius bound](https://neilsloane.com/doc/Me114.pdf#page=5) rules out a binary [12,6] code of radius two; a shorter bank would pad with unused code coordinates (zero check-matrix columns) to length 12 without changing the covering radius. Thus at least 13 nonzero names are necessary. This is sharp even with weight at most three per name. A fourteen-name bank counting the anchor is:

```
0, 3, 4, 6, 8, 13, 18, 19, 35, 37, 41, 44, 48, 49
```

It saves one name against the two disjoint triples construction without losing any of the 63 cut addresses. The lower bound does not assume the weight cap. An elementary replay verifies construction:

```js
const B=[0,3,4,6,8,13,18,19,35,37,41,44,48,49];
const pop=x=>x?1+pop(x&(x-1)):0;
const A=new Set(B.flatMap((a,i)=>B.slice(i+1).map(b=>a^b)));
if(B.some(x=>pop(x)>3)||A.size!==63||A.has(0))throw Error("chart");
```

Compare the [lost-address versus lost-value distinction](https://github.com/eliottcassidy2000/math/blob/1f970ef4c4943d2e68242b91360bd1220ff7f6d1/research/littlewood-gilbreath-guard-bank-crt-count-and-erased-address.md): yes/no detection of a missing address here is the jump from order 32 to at most 16. The covering code is the exact combinatorial encoding, not an assertion of positive cut gluing.
