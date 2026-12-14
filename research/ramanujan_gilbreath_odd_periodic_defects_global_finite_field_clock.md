# Odd-period Gilbreath defects force globally periodic clean rails

For the clean four-color guard put S for the forward address shift and Δ=1+S over F₂. A mark e_t(i)=e_t(i+1)=1 requires (Δ^(t+1)b)_i=0; e_t=Δ^t e. Assume e is spatially periodic with **odd** period p>1 and is not constant. Let L=2^u−1, u=ord_p(2), and let A be the first power of two ≥p−1. Then every infinitely clean rail satisfies
```
b_(i+AL) = b_i for every i≥0.
```
No spatial transient is needed. Constant-one defects force constant rails; constant-zero defects impose no check. This is a structural strengthening in the odd case of the [arbitrary-period finite horizon algorithm](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/research/gilbreath_arbitrary_periodic_defect_compact_horizon_cayley_hamilton_20261214.md). The universal bound need not be sharp. This says nothing about whether prime gaps realize a periodic defect tape.

## One recurring mark gives an explicit recurrence

Over F_(2^u), the pth roots of unity diagonalize S on spatially p-periodic flags (p is odd). The eigenvalues of Δ are 1+ζ, which are zero for ζ=1 and have order dividing L otherwise. Thus e_t repeats with period L as soon as t≥1. Nonconstant input implies its repeating part is nonzero.

Use polynomial addresses z, Z=z^p, and w=1+z. A recurring mark at site i and time t≥1 gives rows z^i·w^s U^j, j≥0, s=t+1, U=w^L. Each row is also available after shifting by an arbitrary nonnegative power of Z. Set R=Z^(L/p), Q=1+R. The field clock gives the polynomial identity, in rational form,
```
U = (1+z^(L+1))/(1+z)
  = R + Q/w .
```
So the available row module over F₂[Z] contains z^i Q^j w^(s−j) for every j≥0, by expanding (U+R)^j. Let m be any integer at least max(p−1,s). Take j=m−p+1,…,m nonnegative, and multiply the corresponding row by Q^(m−j). Their span contains
```
z^i Q^m w^(s−m) · span_F₂[Z]{1,w,…,w^(p−1)}.
```
The displayed span is all of F₂[z]: the powers of w are a triangular basis of residues 1,z,…,z^(p−1) and every higher power of z reduces by z^p=Z. Because s≤m, the factors w^(m−s)z^k are polynomials. Consequently the module contains z^(i+k)Q^m for all k≥0. Negative powers in the displayed expression are only common factors in the rational proof; each original generator and each produced check is a polynomial. It follows that (1+S^L)^m b vanishes at all addresses ≥i. Raising the exponent to the next power of two gives a pure spatial period there.

## Tighten it on the tail, then remove the transient

There is a recurring mark in some column at time 1 or 2: if e_1 is nonzero and has no adjacent ones, any isolated one produces an adjacent pair in e_2. When p=3 use time 1: e_1 is nonzero with even number of ones on the three-cycle, so it has an adjacent pair. Thus s≤p−1 in every case (s≤3 for p≥5), and the previous proof with m=p−1 gives period AL on a tail.

A recurring mark also occurs at **site zero** at some time t≥1. Otherwise the binary time sequence a_t=e_t(0) would have no falling edge because e_t(1)=a_t+a_(t+1), and the mark is exactly a fall from 1 to 0. The temporal sequence is cyclic, so a_t would be constant, then e_t(1)=0 throughout. Repeated forward differences in time make every later spatial site vanish; spatial p-periodicity makes the entire recurrent defect zero, a contradiction. The first part at site zero, with any m≥max(p−1,s), now supplies a possibly bigger global period. Translate a given pair i,i+AL forward by a multiple of this global period, compare on the tail using the smaller period, then translate back. This makes AL a period even at address zero.

## Two geometric and algebraic links

Clean equality actually propagates to **every dyadic distance**: if e_t(i)=e_t(i+2^r)=1, then b_t(i)=b_t(i+2^r). For the induction, if the midpoint is flagged, use the two half-distance equalities at time t. Otherwise the flags at i and the midpoint both become one after 2^(r−1) steps, because that time advance is 1+S^(2^(r−1)). The smaller-distance equality at that later row cancels the midpoint rail. Thus one may use dyadic comparisons without assuming the flags between those endpoints are one. This may help reduce the period further. The known p=3 example has exact period six, and exact finite elimination finds that even p=5 and p=7 need at most 2p, much less than the general bound at p=5.

The [mixed-primary Frobenius precision rule](https://github.com/eliottcassidy2000/math/blob/3e3fbd574f996697d13027be5023fd0a55ae81cc/research/frobenius_mixed_primary_partial_jet_orbits_and_single_cycle_threshold_20261214.md) separates a tame clock from principal precision. Here the same finite-field clock L first makes physical translations and time shifts commensurate, while polynomial powers Q^m are the extra repeated-root precision needed to turn that relation into a rail recurrence. The [dyadic terminal fold](ramanujan_gilbreath_global_half_period_by_terminal_pair_fold.md) is complementary: on finite defect tapes there is no nonzero recurring odd-period sector, so the paired boundary rather than a repeating field clock supplies its sharp certificate.

## Small exact census

Once the proven bound AL is imposed, the rail operator on AL sites is eventually periodic with transient at most A and temporal period dividing AL. Indeed (over F_(2^u)) each generalized eigenspace of S has nilpotent block length at most A, and the nonzero eigenvalues of Δ have order dividing L. The first A+AL rows suffice for the following census including nonminimal defect periods. For p=3,5,7 the numbers of nonzero flags whose *least common period for all clean rails* equals 1, p or 2p are respectively (1,3,3), (1,20,10), (1,98,28). The maximum solution-space dimension at those three strata is 1, 2 or 3 in each case.

```js
function audit(p){
 const rot=(x,n,p)=>((x>>BigInt(n))|(x<<BigInt(p-n)))&((1n<<BigInt(p))-1n);
 let L=1;while(L%p)L=2*L+1;let a=1;while(a<p-1)a*=2;const W=a*L,N=1<<p;
 const tests=Array.from({length:W+a},(_,t)=>{let f=0n;for(let s=t+1;;s=(s-1)&(t+1)){f^=1n<<BigInt(s%W);if(!s)break;}return Array.from({length:W},(_,i)=>rot(f,(W-i)%W,W));});
 const hist={},md={};
 for(let e=1;e<N;e++){
  const piv=new Map();function red(v,m){while(v){const k=v&(-v);if(!piv.has(k)){if(m)piv.set(k,v);return v;}v^=piv.get(k);}return 0n;}
  for(let t=0,f=BigInt(e);t<tests.length;t++,f^=rot(f,1,p)){
   let m=f&rot(f,1,p);if(!m)continue;
   for(let i=0;i<W;i++)if(m&(1n<<BigInt(i%p)))red(tests[t][i],true);
   if(piv.size===W-1)break;
  }
  let min=W;for(let d=1;d<W;d++)if(W%d===0){
   let ok=true;for(let i=0;i<W&&ok;i++)ok=!red((1n<<BigInt(i))^(1n<<BigInt((i+d)%W)),false);if(ok){min=d;break;}
  }
  hist[min]=(hist[min]??0)+1;md[min]=Math.max(md[min]??0,W-piv.size);
 }return {p,L,W,hist,md};
}
for(const [p,u,v] of [[3,3,3],[5,20,10],[7,98,28]]){
 const r=audit(p);
 if(Object.keys(r.hist).length!==3 || r.hist[1]!==1 || r.hist[p]!==u || r.hist[2*p]!==v || r.md[1]!==1 || r.md[p]!==2 || r.md[2*p]!==3)throw Error(JSON.stringify(r));
}
```
