# Exact clean rails for two defects separated by three dyadic lanes

For two unit defects at i<j with **j−i=3·2^h**, the infinitely clean rail space has exactly **h+2 free bits**. Its rails have period dividing **2^(h+1)** from site zero, independently of how far the defects are translated. Half the rails have exactly that least period. This gives an explicit infinite family attaining half the first dyadic block Q when i=0, j=3·2^h, without computing its Smith form. It does not assert a universal Q/2 bound for all defect tapes.

We use the [finite-defect dyadic periodicity theorem](https://github.com/eliottcassidy2000/math/blob/bb956a167b004bcd487cbfa650e5e528243fc95c/research/gilbreath_finite_defect_smith_dyadic_periods_and_parity_descent_20261214.md) for a priori removal of transients. Its excluded single-spike phases cannot be these tapes: in a Pascal phase of a spike at j, the smallest positive offset that occurs is a power of two (the lowest set bit of the time that survives truncation). This remains true after every halving used below. Write S for the spatial left shift, Δ=1+S, e for the defect flags and b for the rail. In a clean cone, a marked adjacent pair of ones in Δ^t e at i imposes (Δ^(t+1)b)_i=0.

## Gap three: two adjacent dyadic lanes lock

Let e have spikes at j−3 and j. At odd t, the flags at j−1 and j are both one. The check at j−1 is (1+S²)^((t+1)/2)b=0 there, for every positive exponent. Binomial triangular inversion in the pair-step coordinate means b is constant along the parity opposite j on the forward tail. A priori periodicity makes this true back to the beginning. Subtract that global constant, so the opposite parity is zero.

At t≡3 mod 4, the flags at j−2 and j−1 are both one. Their checks at j−2 give (1+S⁴)^l b=0 there for every l≥1. The same binomial argument makes b constant at j−2+4n for all n≥0. At t≡2 mod 4 the flags at j−3 and j−2 are both one: the first is 1+binom(t,3)=1 and the second is binom(t,2)=1 in F₂. The checks at j−3 now use
$$
 (1+S^4)^l(1+S)^3,\qquad l\ge0.
$$
After removing opposite-parity terms, these say (1+S⁴)^l (1+S²)b=0 at j−2 for all l≥0. Triangular inversion gives b_(j−2+4n)=b_(j+4n) for every n. Thus b is constant separately in its two parity classes everywhere. Conversely a 2-periodic b kills every check with t≥1, and the top flags have no adjacent ones, so it is clean.

## Exact lifting when defects occupy one parity

For any of the dyadically doubled tapes, e is supported on one parity. Its rightmost site j is again paired with j−1 at odd times, forcing the opposite-parity rail constant as above. Subtract this constant; it never affects checks of positive order. Let E and B be the restrictions of e and b to the parity of j, with spatial indices compressed by two.

At every even time 2u the flags remain on that parity, so there is no adjacent test. At time 2u+1 each surviving flag in the even-time row duplicates at its own site and, if present, its left neighbor. A marked pair from one duplicated flag starts on the opposite parity and its test Δ^(2u+2) on the rail is zero there automatically. A marked pair straddling two duplications starts on the retained parity: it is present exactly when two neighboring flags in Δ^u E are one. Its rail test is exactly (Δ^(u+1)B) on the compressed tape, because Δ²=1+S². This includes i=0; only a duplicate at a negative site is discarded. Thus splitting off the opposite-parity constant and compressing is an equivalence, not just a necessary condition.

Iterate h times and apply the gap-three result. Equivalently, the original rail has one independent constant on each of the h lanes
$$
 i'\equiv j+2^t\pmod{2^{t+1}},\qquad 0\le t<h,
$$
and two independent constants on the remaining residue class modulo 2^h, one for each lift of that class modulo 2^(h+1). The latter two constants are unequal on exactly half the rails, which then have least period 2^(h+1). For any 0≤d≤h+1 there are exactly 2^(d+1) rails with period dividing 2^d: beyond the d parity decisions the surviving classes must all merge to one constant.

## Replay and scope

The [single-defect lane computation](https://github.com/eliottcassidy2000/math/blob/a8671e33198d65361338f4db0a2723ca2cd35c63/research/gilbreath_single_defect_exact_dyadic_lane_clean_rank_20261214.md) has a genuinely free translated lane. Here the second defect locks that lane to its partner at the smallest scale; the upper dyadic levels restore only one constant each. The replay checks 245 placements at h=0,…,4, including folded periods 2^h, 2^(h+1), 2^(h+2) and 4Q. The argument does not assume the actual prime-gap array enters this clean palette, nor does it cover recovery after a defect produces a middle color.

```javascript
function syl(t){let a=0n;for(let s=t;;s=(s-1)&t){a|=1n<<BigInt(s);if(!s)return a;}}
function rows(j,e,Q){let u=e,out=[];for(let t=0;t<Q;t++,u^=u>>1)for(let i=0;i<j;i++)if((u>>i&3)===3)out.push(syl(t+1)<<BigInt(i));return out;}
function dim(rows,Q,D){const N=Q*D,M=(1n<<BigInt(N))-1n,n=BigInt(N);let rank=0,B=[];for(let v of rows)for(let b=0;b<D;b++){
 let x=v<<BigInt(Q*b);x=(x&M)^(x>>n);
 while(x){const i=x.toString(2).length-1;if(B[i])x^=B[i];else{B[i]=x;rank++;break;}}
}return N-rank;}
function qdim(R,d){let B=[],rank=0;for(let y of R){let x=0n;while(y){x^=y&((1n<<BigInt(d))-1n);y>>=BigInt(d);}while(x){let j=x.toString(2).length-1;if(B[j])x^=B[j];else{B[j]=x;rank++;break;}}}return d-rank;}
function test(){
 let checks=0;
 for(let h=0;h<=4;h++){
  const L=2**h;
  for(let i=0;i<=48;i++){
   const j=i+3*L;let Q=1;while(Q<=j)Q*=2;
   let e=(1n<<BigInt(i))|(1n<<BigInt(j)),out=[];
   for(let t=0;t<Q;t++,e^=e>>1n)
    for(let k=0;k<j;k++)if((e>>BigInt(k)&3n)===3n)out.push(syl(t+1)<<BigInt(k));
   const d=qdim(out,2*L);
   if(d!==h+2||qdim(out,4*L)!==d||qdim(out,L)!==d-1||dim(out,Q,4)!==d)
    throw Error(JSON.stringify({h,i,j,d}));
   checks++;
  }
 }
 return checks;
}
console.log(test());
```
