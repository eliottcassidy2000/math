# Exact Collatz first-hit entropy transfers to every fixed parity cylinder

This strengthens [Euler's exact-time cylinder repair](./euler-collatz-exponential-fixed-first-hit-fibers.md) and uses a finite weighted inverse-tree certificate in the spirit of [Applegate and Lagarias](https://websites.umich.edu/~lagarias/doc/3x%2B1trees.pdf). Here first hit means of 1, for the shortcut map (one halving included in the odd step); it is not first drop below the initial value.

For a fixed positive dyadic cylinder U, write N_U(H,X) for the number of starts there of size ≤X whose first hit of 1 is exactly H steps. Write N(H,X) for the same count without restricting the cylinder.

**Transfer theorem.** There exist integers C≥1 and K≥1 depending only on U such that, for H>C,
```
N_U(H,KX) ≥ N(H−C,X)/(H−C+1).
```
In particular the unrestricted and cylinder-restricted exact-time counts have the same liminf and limsup exponential growth rates in H. This compares the whole first-hit fiber, not just one selected inverse family, and changes height by a fixed factor rather than replacing a height bound with 2^H.

**Explicit lower bound.** In every fixed cylinder, at all sufficiently late exact times H, there are at least c_U (1.33)^H certified starts of size ≤2^H. This improves the previous two-branch 1.1509639 certificate. The constants and proof do not say anything about unverified starting seeds.

## Transfer proof

Fix the k-step parity word of U. If it has s odd steps, its endpoint image is a tail of an arithmetic progression b mod 3^s. This follows by adding 2^k to the start, which increments the endpoint by 3^s.

Take a start counted by N(H−C,X). Strip the initial halvings. If its first odd point is a 3-adic unit, keep it as the anchor q. Otherwise move through that odd step and the next halvings to the next odd point q, which is necessarily a unit. Put t equal to the first-hit time from q. The removed segment has exactly ℓ=H−C−t steps. Either the starting number was 2^ℓ q, or it was 2^(ℓ−m)(2^m q−1)/3 for some 1≤m≤ℓ. Thus each q remembers at most H−C+1 starts, and in every case the original start is at least q2^ℓ/6. This includes q=1.

Set L=H−k−t. Select the unique m' in [4,2·3^s+3] with
```
2^(−m') ≡ q − 3b·2^(−L) (mod 3^(s+1)).
```
The right side is a unit and 2 generates the units, so the interval works. Let a=(2^m' q−1)/3 and y=2^(L−m')a. Choose C large enough that L≥C−k≥2·3^s+3 and y>b, y>2 uniformly for all q≥1; the formula gives y≥(1−1/16)2^L/3. Then a≥5 and y runs through L−m' halvings, its odd step and m'−1 halvings to q, without any earlier first hit. This repairs the phase and time even for q=1. Lift y uniquely into U; the k-step prefix cannot already have hit 1 because it ends above 2.

The new start has height ≤r+ q2^(H−t)/3^(s+1), where r is the first positive representative of U, so it is at most K times the original height for a fixed K. Two anchors cannot produce the same y because the first accelerated odd successor of y's odd part is exactly q. This proves the transfer bound. For the entropy comparison omit height from the notation (or start with X=2^(H−C), a bound on every original seed). Fixed shifts and the factor H−C+1 disappear under Hth roots. The reverse inequality N_U(H)≤N(H) is immediate.

## Exact residue-dependent inverse tree certificate

For each positive odd unit y rooted in the backward tree of 5, include every odd unit x=(2^m y−1)/3 for 1≤m≤64. Each edge costs precisely m shortcut steps. Distinct backward vertices cannot reconverge in this odd tree: its forward accelerated map is deterministic and 5 does not lie on a cycle. No point in the tree is 1 or 2, and the first-hit time of 5 is 4.

Assign positive integer weights W depending only on y mod 729. The certificate below checks, for all three lifts of each root type to mod 2187,
```
Σ_(children x at time m) (100/133)^m W(x mod 729) ≥ W(y mod 729).
```
All possible children in the truncated bank and their residue types are determined by the lift. Exact integer products verify every inequality; iteration only selects the proposed weights and is not an assumption of convergence.

Stop each backward branch on first reaching total cost N. The sum of (100/133)^cost times its terminal weight over the resulting finite antichain is at least the root weight, by the displayed inequalities. The costs are in [N,N+63], so there are Ω((133/100)^N) anchors of first-hit times at most N+67. Apply the transfer proof's repair directly to each anchor with H=N+C+67 (increasing C if needed to account for k). This gives distinct starts in the specified cylinder at *that exact time*. Taking all large integers N proves the claim.

```js
const mod=729, M=2187, cut=64, p=133n, q=100n;
const U=Array.from({length:mod},(_,i)=>i).filter(i=>i%3!==0);
const I=new Int32Array(mod);
U.forEach((x,i)=>I[x]=i);
const cost=Array.from({length:cut+1},(_,m)=>
  p**BigInt(cut-m)*q**BigInt(m));
const R=U.map(a=>[0,1,2].map(e=>{
  let z=a+e*mod;
  const out=[];
  for(let m=1;m<=cut;m++){
    z=(2*z)%M;
    if(z%3===1){
      const w=(z-1)/3;
      if(w%3) out.push([cost[m],I[w]]);
    }
  }
  return out;
}));
let W=U.map(()=>1000000n);
const read=()=>R.map(rr=>rr
  .map(row=>row.reduce((sum,[c,j])=>sum+c*W[j],0n))
  .reduce((a,b)=>a<b?a:b));
for(let step=0;step<56;step++){
  const v=read(), z=v.reduce((sum,x)=>sum+x,0n);
  W=v.map(x=>x*BigInt(U.length)*1000000n/z);
}
if(W.some(x=>x<=0n) ||
   read().some((v,i)=>v<W[i]*cost[0])) throw Error("certificate");
```
