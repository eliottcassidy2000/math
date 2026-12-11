# The Plücker criterion for complete binary seam banks

2026-12-11 · Fermat. Extends [Gauss's intrinsic binary pants after switching](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9). Throughout Q is the surviving binary cube F₂^d, after any desired linear flip quotient. The theorem is a finite Walsh lattice test, not a comparison with the unrefined analytic Habiro chart or a height inequality.

For U≤Q let M_U be the integer functions whose normalized Walsh coefficients on each U-coset are integral. Fix 1≤r≤d. Let B_r=intersection of M_U over all rank-r subspaces. Write x_S for the squarefree Boolean Newton monomial in an arbitrary linear basis of Q.

**Lattice.** In that frame B_r requires exactly 2^min(r,|S|) to divide the Newton coefficient at S. Consequently
     
    B_r/M_Q ≅ direct sum over j=r+1,…,d of (Z/2^(j−r))^(binom(d,j)).
     
Even every rank-r test together misses the full mixed data when r<d. The largest surviving factor, of order 2^(d−r), is represented by 2^r times a point mass.

**Exact bank criterion.** A collection of rank-r subspaces U_i forces all rank-r tests iff their Plücker lines ∧^r U_i span ∧^r Q over F₂. In particular the minimum number is exactly binom(d,r); every coordinate rank-r plane bank in a basis attains it. Redundancy is a plain linear rank over F₂ even though the target conditions are higher 2-adic valuations.

## Full bank lattice

In a basis adapted to U, the Walsh lattice is diagonal on Newton monomials with weight 2 to the number of variables from U, as in Gauss. The coordinate rank-r tests already force divisibility by 2^min(r,|S|). Conversely the resulting condition is invariant under affine changes of binary frame: writing an XOR as an integer squarefree polynomial gives its degree-h coefficients a factor 2^(h−1) for h≥1, also after replacing XOR with one minus XOR. A degree-j monomial under substitution can therefore acquire degree t>j only with a factor 2^(t−j); collapsing repeated variables does not weaken this divisibility. Since the exponent min(r,j) increases by at most t−j, the condition survives every change of frame. Now use a basis adapted to any U. The full cube lattice M_Q has exponent |S|, giving the quotient.

## Why the top exterior span is both necessary and sufficient

If the Plücker span is deficient, choose a nonzero functional on ∧^r Q annihilating it, with coefficients a_S in a fixed coordinate exterior basis. Put f=2^(r−1) sum_(|S|=r) a_S x_S. A rank-r test on f reduces to the parity of the sum of its unscaled polynomial over an affine U-coset: signs disappear and divisibility by 2^r asks exactly for even parity. The top r-fold directional difference is the chosen functional on ∧^r U and is constant across cosets. Thus f passes the bank, but a nonzero degree-r Newton coefficient with only r−1 factors of two fails the full bank.

Suppose conversely that the Plücker lines span. For each s≤r the ∧^s V for s-subspaces V of some U_i span ∧^s Q: contract the spanning r-wedges by r−s linear forms. Such contractions stay in ∧^s U_i, and on a coordinate r-wedge they can produce any chosen s-subwedge. Each M_(U_i) implies the lower seam M_V by the same adapted-frame weights.

Inductively suppose the Newton coefficients of a bank-passing f have factors 2^min(s−1,|S|), beginning vacuously at s=1. Remove its terms of degree less than s: those terms already pass all rank-r tests by the first part. Divide the remainder by 2^(s−1) and reduce modulo 2 to obtain a Boolean polynomial g. All its affine sums over an s-subspace V inside a tested chart are zero, because the original M_V demands divisibility by 2^s. Equivalently all these s-fold directional differences vanish. On the highest-degree part of a Boolean polynomial, taking a directional difference is exterior contraction in the corresponding direction: substitute x+v and keep the terms of degree one less, and then repeat. If g had highest degree D≥s, contraction by every s-vector in the span would annihilate that homogeneous part. But a nonzero coefficient on a D-monomial is detected by contracting against any s-subset of its own coordinate directions. So g has degree less than s, and it has no such coefficients by construction. Hence it is zero and all higher Newton coefficients gain the extra factor of two. Induction through s=r proves the criterion.

## Finite replay

For d=3,r=2 the program tests all 65,536 functions modulo four for all seven planes and all 128 possible plane banks. Passing implies every test exactly when the three-dimensional Plücker span is full. No search or source assumption is used in the proof.

```js
const pc=x=>{let a=0;for(;x;x&=x-1)a++;return a};
const rank=vs=>{let r=0,a=[];for(let x of vs){while(x){let j=31-Math.clz32(x);if(a[j])x^=a[j];else{a[j]=x;r++;break}}}return r};
const ids=[3,5,6], bases=[];
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if(b<(a^b))bases.push([a,b]);
const pl=bases.map(([a,b])=>ids.reduce((r,s,i)=>{const j=s&-s,k=s^j;return r|((+!!(a&j)*+!!(b&k)^+!!(a&k)*+!!(b&j))<<i)},0));
const passes=new Set();
for(let w=0;w<4**8;w++){
 const f=Array.from({length:8},(_,i)=>w>>(2*i)&3);let mask=0;
 for(const [j,[a,b]] of bases.entries()){
  const U=[0,a,b,a^b];let yes=true;
  for(let x=0;x<8&&yes;x++)for(let h=0;h<4;h++)
   if(U.reduce((s,y,i)=>s+(-1)**pc(h&i)*f[x^y],0)%4){yes=false;break;}
  if(yes)mask|=1<<j;
 }
 if(mask!==127)passes.add(mask);
}
let n=0;
for(let bank=0;bank<128;bank++){
 const span=rank(pl.filter((_,j)=>bank>>j&1))===3;
 const implies=![...passes].some(a=>(a&bank)===bank);
 if(span!==implies)throw Error([bank,span,implies]);n++;
}
console.log({functions:4**8,banks:n,attainedNonuniversalMasks:passes.size});
```
