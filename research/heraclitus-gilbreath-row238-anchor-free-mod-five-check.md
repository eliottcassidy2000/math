# Row-238: a shortest translation-invariant checksum that separates the two heights

[Kaczynski's wheel alias](https://github.com/eliottcassidy2000/math/blob/673d69464b6d9da0e74e053ef4310e78eff0fea9/research/gilbreath-row238-translated-wrong-height-global-wheel-alias.md) preserves all finite wheel acceptance tests for suitable translations of the wrong-height tape. [Euler's rephased fence](https://github.com/eliottcassidy2000/math/blob/c6e39335709f89c993e0b5c5099b5a36280387c9/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md) addresses adjacency, with actual prime realizability still conditional. Here a new measurement instead resolves the relative eight-profile height without a position anchor.

In the [eight-site model](./heraclitus-gilbreath-row238-period-two-minimal-mod-five-height.md), sites 133,138,140 independently shift by +4a,+4b,+4c from the all-low offsets. Their shared height bit is f=(1−a)(b XOR c). On the complete index interval [133,140], double **133 and 135 only**, and give every other site weight one. All weights are positive, sum to 10, and the active weights are (2,1,1). Thus translating the whole tape by any integer does not change the sum modulo five. The all-low absolute reference sum is 1,919,043,282, congruent to 2; this is also the all-low residue computed relative to the first site, since the weights sum to 0 mod 5. The height bit is one exactly when the residue is 1, including on the actual tape; the all-low wrong-height translation always gives 2.

## Joint sharpness

Any observation that does not include all three marks fails: each bit changes f for at least one assignment of the other two. Thus a contiguous interval must have at least eight sites. A positive integral weight sum on it is at least 8 and must be divisible by five for translation invariance, so 10 is minimal. A maximum weight of one gives equal weights at the three marks and fails; the displayed maximum weight two is sharp. The plain mod-5 optimum from the previous note excluded even weights with arbitrary decoder at any smaller physical modulus, and that lower bound remains valid with the extra invariance requirement.

For completeness, for arbitrary weights modulo five, the three active residues must have B=C≠0 and A/B=±2. Indeed B,C must both be nonzero. If unequal and not opposite, {0,B,C,B+C} has size four, so its translate (all four a=1 assignments) cannot avoid both upper labels B,C. If C=−B, a translate of {0,±B} would have to equal {0,±2B}; comparing sums gives A=0, which fails. With equal B,C, the a=1 face has residues A+{0,B,2B}; it avoids B iff A/B is neither −1,0,1. This also counts exactly **seven** minimum-total-weight patterns on eight sites: raise A alone to 3; raise A to 2 and one of the five fixed weights to 2; or raise both B and C to 2. Six of the seven use max weight 2.

Period-two positive weights can achieve anchor independence but require at least ten sites. Length eight gives four of each parity and forces A=−B mod 5, which fails the height criterion. Length nine gives four of one parity and five of the other and forces one active weight to vanish. Ten gives five of each parity, so any ten-site interval containing the three marks can use odd/even weights 2,1, provided the two extra relative sites are fixed in the model. This compares the prior eight-site period-two checksum (not invariant) with a shortest anchor-free one, not with recovery of all three raw bits.

## Replay

```js
const P=[191904277,191904287,191904299,191904329,191904359,191904367,191904379,191904409];
const W=[2,1,2,1,1,1,1,1];
const S=P.reduce((s,p,j)=>s+p*W[j],0);
if(S!==1919043282)throw Error("baseline");
let count=0;
for(let z=0;z<5;z++)for(let x=0;x<8;x++){
  const a=x>>2,b=(x>>1)&1,c=x&1;
  if(Number((S+10*z+4*(2*a+b+c))%5===1)!==(1-a)*(b^c))throw Error("replay");
  count++;
}
if(count!==40)throw Error("count");
```

A genuinely acquired aggregate is required; no finite bank of the original divisor tests is promoted to that observation. This certifies the named eight relative profiles, not arbitrary paths allowed by the larger coarse sieve and not the infinite prime-2 wall.
