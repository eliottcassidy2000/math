# Bounded runs on a fixed additive Wolfram orbit

For a nonmonomial additive binary rule of any finite radius and a fixed nonzero finite seed, a subsequence has bounded run count **if and only if a particular shifted time has bounded binary digit weight**. The clock is determined by the rule and the seed, not chosen separately at each depth. For the single-site seed of Rule 150 this gives a sharp all-depth bound: among positive times with exactly k one-bits, the minimum number of one-runs is

**(2^(k+1) + (−1)^k)/3**, attained at time 2^k−1.

## Exact clock and a quantitative bound

Remove Laurent monomial factors (translations); let F and P encode the rule and seed with constant term one. Set S=(1+x)P, so the number of one-runs is half the coefficient weight of SF^t. Endpoints are counted using zero padding. Write F=G^e with e maximal, equivalently e the gcd of its irreducible multiplicities. Strip the largest power G^c dividing S, writing S=HG^c. Then H is not divisible by G and the shifted clock is **m=et+c**. Write D=max(deg H,deg G), W=wt(HG^m). The explicit inequalities are

```
popcount(m) ≤ 2^D W − 1,
W ≤ wt(H) · wt(G)^popcount(m).
```

The second is immediate by Frobenius. For the first, process the digits of m from low to high. A current factor R with constant term one, applied to the rest of the clock, produces its two parity sections of R G^b at a digit b. The remaining G-power factors out on each section by Frobenius. Ignore zero sections and strip any x-monomial from each surviving section separately. The total weight is the sum of the resulting branches' weights. The degree of every normalized R stays at most D. Count repeated section states with multiplicity: their addresses differ even when the polynomials are equal.

Follow one branch on which G never divides R. Such a child always exists: if both parity sections were divisible by G (zero allowed), then G² would divide R G^b; as b≤1 this contradicts G not dividing R. Stripping x does not affect divisibility because G(0)=1. A genuine branching step on this distinguished route contributes another nonzero terminal leaf, so there are at most W−1 of them.

Between branching steps, R G^b has no odd section: its constant one forces the even section to be the nonzero child. Hence R G^b=(R')² exactly. A repeated state over L nonbranching steps would therefore give R^(2^L−1)=G^l, where l is the L-digit clock block written low digit first. Compare all valuations of G, whose gcd is one. Then 2^L−1 divides l, so the block is all zeros or all ones. The all-ones case forces R=G and is impossible on this route. Thus any repeated-state loop in a nonbranching segment consumes only zero digits. There are at most 2^D normalized degree-bounded states, so each segment pays for at most 2^D−1 one-digits. The total is at most (W−1)+W(2^D−1), as claimed.

This also gives a finite-state decision method at any fixed run cap: track the multiset of normalized section polynomials, rejecting once it has more than twice the cap many entries, and check the sum of coefficient weights at the end. The state set is finite and the transition is exact. This is a statement about every time of one fixed additive orbit, unlike building a different finite ancestor for each time.

## Sharp Rule 150 singleton proof

For G=1+x+x², define A(t)=wt(G^t) and B(t)=wt((1+x)G^t). Parity sections give

```
A(2t)=A(t),       A(2t+1)=A(t)+B(t),
B(2t)=2A(t),      B(2t+1)=2A(t).
```

The last identity uses (1+x)G=1+x³. Thus the run count is A(floor(t/2)). Each consecutive binary block of l ones in an exponent contributes a multiplicative factor J_l to A: strip trailing zeros, evaluate the lowest block by the recurrence above, and then repeat on the remaining blocks. Here J_0=1, J_1=3, and J_l=J_(l−1)+2J_(l−2), giving J_l=(2^(l+2)−(−1)^l)/3. For a,b≥1, J_a J_b>J_(a+b): the difference at b=0 is zero, at b=1 it is 2(J_a−J_(a−1))>0, and the same positive recurrence continues it. Thus holding the number of one-bits fixed, merging them into one interval minimizes A. To minimize runs at a time with k one-bits, set the lowest bit and place the remaining k−1 in one consecutive block. The example 2^k−1 does that. For k=1 the sole minimizer is t=1; for k≥2 the minimizers are t=1+2^j(2^(k−1)−1), j≥1.

For Rule 90, normalized F=(1+x)². Its singleton run count is exactly 2^popcount(t); two adjacent seed ones instead have 2^(popcount(t+1)−1) runs, illustrating why the seed-dependent shift is essential.

Related archive controls: [fixed-seed solid intervals](https://github.com/eliottcassidy2000/abstract-structures/blob/1f29a1753d924373c9a974949bf2d5c722bde2c1/abstract-concepts/additive-wolfram-solid-interval-fixed-seed-criterion.md) is the one-run predecessor; [named Pascal addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/8c39cec/abstract-concepts/two-dyadic-holes-moving-pascal-address.md), [marked Collatz carries](https://github.com/eliottcassidy2000/abstract-structures/blob/5f69ab0/abstract-concepts/collatz-signed-table-marked-carry-and-odd-core-capacity.md), and [fixed origin versus seed on a Gilbreath arm](https://github.com/eliottcassidy2000/abstract-structures/blob/a4e9c48/abstract-concepts/gilbreath-terminal-fixed-seed-triangular-arm.md) motivate keeping the clock, the persistent branch, and the quantifier separate. The result uses additive parity sections. It does not assert a run-count law for Rule 30 or determine its center sequence.

## Small exact replay

```js

const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const width=x=>x===0n?0:x.toString(2).length;
const strip=x=>{if(!x)return x;while(!(x&1n))x>>=1n;return x;};
function mul(a,b){let out=0n;while(b){if(b&1n)out^=a;b>>=1n;a<<=1n;}return out;}
function pow(a,n){let p=1n;while(n){if(n&1n)p=mul(p,a);a=mul(a,a);n>>=1n;}return p;}
function rem(x,g){while(x&&width(x)>=width(g))x^=g<<BigInt(width(x)-width(g));return x;}
function sections(x){let E=0n,O=0n,p=1n;while(x){if(x&1n)E|=p;if(x&2n)O|=p;x>>=2n;p<<=1n;}return [strip(E),strip(O)];}
function test(H,G,t){
 let Q=[H], sp=H, n=t, branch=0, run=new Set([H]), ones=0;
 const D=Math.max(width(H),width(G))-1;
 while(n){
   const b=n&1n;n>>=1n;
   const go=x=>sections(b?mul(x,G):x).filter(Boolean);
   const next=go(sp);Q=Q.flatMap(go);
   if(next.length===2){branch++;run=new Set();ones=0;}
   else if(b){ones++;}
   sp=next.find(R=>rem(R,G)!==0n);
   if(!sp)throw Error("no deficient section");
   run.add(sp); if(ones>=2**D)throw Error("unpaid clock digits");
 }
 const w=pop(mul(H,pow(G,t)));
 if(w!==Q.reduce((n,x)=>n+pop(x),0)||branch>=w||pop(t)>w*2**D-1)throw Error("bad spine");
}
let checked=0;
for(const g of [3n,7n,11n,13n,19n,21n])for(let h=1n;h<24n;h+=2n)if(rem(h,g))for(let t=0n;t<45n;t++){test(h,g,t);checked++;}
for(let k=1n;k<10n;k++){
 const t=(1n<<k)-1n;
 if(pop(mul(3n,pow(5n,t)))/2!==2**pop(t))throw Error("Rule 90 singleton");
 if(pop(mul(5n,pow(5n,t)))!==2)throw Error("Rule 90 adjacent");
}
console.log({checked});

for(let t=1n;t<600n;t++){
 let a=t>>1n,J=1;
 while(a){let l=0;while(a&&!(a&1n))a>>=1n;while(a&1n){l++;a>>=1n;}
 J*=(2**(l+2)-(-1)**l)/3;
 }
 if(pop(mul(3n,pow(7n,t)))!==2*J)throw Error("Rule 150 block product");
}
```
