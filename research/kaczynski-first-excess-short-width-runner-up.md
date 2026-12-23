# First-excess runner-up at width two, and every width-one fiber

2026-12-23. Completes the short-width cases left implicit in the global first/second location theorems (39c96e14f5d71d0d2ea0fc9cbd03ac99f3faa9ee, 103c8d295dfced394dd6b19b8ae025574eb7e680, with independent even proofs 88bd5c86d1e3def8b22202b1d74ded9d9aee3f50, a0c74b2bf1e0d3d1d1bf5b4a1c8744575aa88096, dfb3459f733603ee43cb2183fe91cda741e5cc99).

## Width two

Let b>=3,m=2b−1, B_j=binom(m,j), C=B_b, K=B_(b+1), J=B_(b+2), L=m. Modulus N=b²+1. The maximum over residues is at the four central words. The second distinct maximum is
  F(0)=1+C(L+K)+J,
at exactly the residues
  {0, b−3, 2b−1, b²−b−1}.
For b=3 the four displayed residues collapse to two (0,5).

Proof for b>=36: write F(t) as the sum of two-digit convolution masses at t+Ne. Choose the same main representation as in the all-radix proof: u_0 congruent t mod b and v=(t−u_0)/b+b e_* both in the b-consecutive middle interval, with u_c=u_0−c. The anti-return imposes c=−e. For 0<=t<N all contributing e lie in [0,2]; the main term, if present, is a valid weighted pair. Every other product is <=T C², T=g_(floor(b/2)−3), and there are at most six products in total. Exclude residues admitting a pair of central digits (maximum), or a pair with one at distance one from central and one central. The main product then is <=g_1² C², since g_2<g_1². Therefore
  F(t) <= (g_1²+6T)C² < g_1 C²,
using (b+1)T<37/400 and g_1(1−g_1)=2g_1/(b+1)>1.6/(b+1). A one-off pair already contributes g_1 C². Hence the runner-up is among the eight one-off digit pairs.

The weight-preserving affine rotation/complement t -> −b t+bm mod N divides these eight pairs into two residue orbits, represented by t=0 and t=b. (Reversing the two digit positions and complementing the wrapped digit implements this map exactly.) Their counts by direct binomial convolution are
  F(0)=1+C(L+K)+J,
  F(b)=(L+C)(K+1).
Their difference is L(C−K)−C−L+J+1>0 since C−K=2C/(b+1) and C>=L. Thus the first orbit wins. Iterating the affine map on zero gives exactly the stated set. The finite small bases 3,...,35 were independently checked by exact residue convolution, including the overlap in base 3.

```js
for(let b=3;b<=35;b++){
 let m=2*b-1,B=[1n];for(let i=1;i<=m;i++)B.push(B[i-1]*BigInt(m-i+1)/BigInt(i));
 let N=b*b+1,F=Array(N).fill(0n);
 for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)F[(i+b*j)%N]+=B[i]*B[j];
 let max=F.reduce((a,c)=>a>c?a:c),sec=F.reduce((a,c)=>c<max&&c>a?c:a,0n),
 win=F.map((x,i)=>x===sec?i:-1).filter(x=>x>=0),
 expected=[...new Set([0,b-3,2*b-1,b*b-b-1])].sort((a,c)=>a-c);
 if(String(win)!==String(expected)||sec!==1n+B[b]*(BigInt(m)+B[b+1])+B[b+2])throw Error("width two "+b);
}
```

## Width one has its own first-excess fold

For lane count one, the prior plateau theorem first exceeds the central binomial at m=2b+1, not 2b−1. Put a=b+1,s=a−1=b, and B_j=binom(2s+1,j). The entire ranked list at this fold is
  F(i)=B_i+B_(s−i), 0<=i<=s,
with the pair i,s−i equal and STRICT decrease as i moves from 0 to floor(s/2). In particular the two maxima are C+1 at 0,s, C=B_s; runner-up is B_1+B_(s−1)=(2b+1)+binom(2b+1,b−1), at {1,s−1} (one residue when b=2).

For strict monotonicity put D_l=B_(l+1)−B_l=2(s−l)B_l/(l+1). At 0<=u<v=s−1−u, the ratio is
  D_v/D_u = ((u+1)/(v+1))² product_(j=u+1)^v (2s+2−j)/j > 1.
The inequality is termwise, since (2s+2−j)/j > ((j+1)/j)² is equivalent to 2j(s−j)>1, true for the displayed positive j<s. The product of the comparison factors telescopes and cancels the prefactor. Therefore F(u)−F(u+1)=D_v−D_u>0 whenever u<v. Symmetry handles the middle pair.

This completes the top-two distinction at the first-excess fold for every width and radix, with binary handled separately by the exact one-hole convolution. The mechanism is the same Ferrers two-axis binomial board, signed fourfold rotation orbit, and retained endpoint hole (compare the binary one-hole count). It is a theorem about weighted modular fibers, not pi digit frequency.
