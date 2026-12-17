# Exact physical cropping of a Pascal tensor costs one shared boundary jet

The [multiband elimination](https://github.com/eliottcassidy2000/math/blob/64fee8e29da1f1f08d538585466f4e95c1ca98da/research/fermat-gilbreath-multiband-carry-local-rank.md) computes the uncropped span of high generators, and the [flat joint mask](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md) gives their actual low coefficients. We can keep those coefficients and restore the **exact physically cropped tensor rank**, not just an upper bound. When the bank misses the last complete-high coordinate the correction in normalized coordinates is rank at most one, with a specific low vector. No claim is made that marked tensors arise on the actual primes.

## A normalization that commutes with the right crop up to an explicit jet

For a selector with T retained high rows, the physical high row coordinates of the no-borrow generator are x_t=binom(s,d−t) for 0≤t<T, and of the borrow generator they are binom(s,d−1−t). Use signed binomials and render them as coefficients of x^t in the corresponding series at infinity. Let D be the maximal possible high degree d across its atoms. Reverse high indices with z=x⁻¹ and scale by x^D. The generators become z^(D−d)(1+z)^s and z^(D−d+1)(1+z)^s. Each carries its **actual low vector**, including the U/W split, selector XOR and retained columns. Sum them over F₂ before taking rank.

Factor H(z)=(1+z)^s₀ from the entire vector-valued series, with s₀ the least origin. The remaining B(z) is a polynomial low-vector tensor: its atoms use exponent s−s₀≥0, and their coefficients are computed by the usual Lucas mask. The physical series is C=HB. The row window corresponds to coefficients j,...,D in z, where j=max(0,D−T+1); any physical coordinates above D are zero. Let
```
p(z)= [C]_degrees below j.
```
Then the physically cropped rows have exactly the rank of coefficients j,...,D of
```
B(z) − H(z)^(-1) p(z).
```
Indeed C−p belongs to z^j times the series ring. Multiplication by the unit H⁻¹ is a triangular invertible operation on z^j/(z^(D+1)), so it does not change the row rank there. This applies to any signed origin s₀.

If j=0, simply take the normalized coefficient rows through degree D. If j=1, p=B₀, the shared first low vector, and the exact normalized kept rows are
```
B_l + binom(−s₀,l) B₀,   1≤l≤D.
```
Thus cropping either commutes with normalization or needs exactly the stated boundary term. In the terminal collar under the [three physical selector bank convention](https://github.com/eliottcassidy2000/math/blob/260b29d740e0812f388db8867b8f2aa3df2aef15/research/gilbreath-prime2-three-selector-xor-sharp-endpoint-budget.md), original endpoint degrees are ≤s−1 for terminal length s, and the available row counts after the QK cut are at least floor(s/Q)−K. Hence D≤T and at most this one top coefficient is missing. Ordinary atoms and reflected terms can be included using their same exact binomial readout, or kept outside if already charged separately. Apply separately to each physical row count. The lemma itself allows any number j of omitted top coordinates.

## The term genuinely matters

Take H=1+z, D=1, T=1. For B=1 the naive cropped normalized row is zero, but the true cropped row is one. For B=1+z the naive row is one, but the true row is zero, since C=1+z². Thus deleting the top coordinate after a common normalization can either invent a rank or lose one. This fixture illustrates the algebraic projection, not an asserted prime endpoint location.

## Exact joint use

Accumulate the low vectors into B's coefficient rows by XOR; only degrees ≤D are needed. Add the boundary vector when j=1 and eliminate. This detects cancellation of low factors and the exact row loss, rather than counting each available high direction as if its low factor were independent. If one wants only a quick upper bound before accumulating, the correction changes the rank of the naively cropped normalized rows by at most one. This complements [the nondyadic common-low-mask savings](https://github.com/eliottcassidy2000/math/blob/472554d5025cedc9c1bfbbdf19a8ad1181f4e74c/research/hardy-gilbreath-three-view-nondyadic-low-address-mergers.md) and the [phase-resolved shared high rank](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md). It is the same distinction as a [Vandermonde comparison with an extra carry bit](https://github.com/eliottcassidy2000/math/blob/e89af5ec9fe113a652735599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md): an invertible operation before projection need not be the same operation after projection.

## Physical-mask replay

Here [E,c] are raw flat-mask labels; the nonzero low factors for either half are derived directly, not assigned independently. The 20,000 checks include signed origins, all three selectors and both directions of rank error from naïve cropping. The two printed examples are interpolable endpoint-address lists, not prime-route witnesses.

```javascript

const bit=(a,b)=>b>=0&&((BigInt(a)&BigInt(b))===BigInt(b))?1:0;
function rank(A){const p=[];for(let v of A)while(v){const k=31-Math.clz32(v);if(p[k])v^=p[k];else {p[k]=v;break}}return p.filter(Boolean).length}
function calc(atoms,Q,P,T,view){
 const D=Math.max(...atoms.map(([e])=>Math.floor(e/Q))),s0=Math.min(...atoms.map(([,c])=>Math.floor(c/Q)));
 const phys=[],V=Array(D+1).fill(0);
 for(let t=0;t<T;t++){let a=0;for(let v=0;v<P-2;v++)for(const [e,c] of atoms)for(const j of view)a^=bit(c,e-Q*t-v-j*P)<<v;phys.push(a)}
 for(const [e,c] of atoms){
  const d=Math.floor(e/Q),s=Math.floor(c/Q), a=c-s*Q,b=e-d*Q;
  for(let v=0;v<P-2;v++)for(const j of view){
   let h=b-v-j*P,k=0;if(h<0){h+=Q;k=1;}if(!bit(a,h))continue;
   for(let i=D-d+k;i<=D;i++)V[i]^=bit(s-s0,i-D+d-k)<<v;
  }
 }
 const j=Math.max(0,D-T+1),B=V.slice(j);if(j>1)throw Error("window");
 if(j===1)for(let i=0;i<B.length;i++)B[i]^=bit(-s0,i+1)*V[0];
 return {trueRank:rank(phys),naive:rank(V.slice(j)),repaired:rank(B),j,phys,V,s0}
}
let seed=1277;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
let low=null,high=null;
for(let z=0;z<20000;z++){
 let Q=rnd(2)?8:16,P=Q/2,e=rnd(5),c=rnd(2*Q)-Q;
 const A=[];for(let i=1+rnd(10);i;i--){A.push([e,c]);let a=1+rnd(Q);e+=a;c+=rnd(a+1)}
 const D=Math.floor(A.at(-1)[0]/Q),T=D+(rnd(2)?1:0),view=[[0],[1],[0,1]][rnd(3)], R=calc(A,Q,P,T,view);
 if(R.trueRank!==R.repaired)throw [A,Q,P,T,view,R];
 if(R.trueRank<R.naive&&!low)low={A,Q,P,T,view,...R};
 if(R.trueRank>R.naive&&!high)high={A,Q,P,T,view,...R};
}
if(!low||!high)throw Error('strictness'); console.log({low,high});

```
