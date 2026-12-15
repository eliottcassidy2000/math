# Width 24: every one of the 240 reachable finer labels has a full fourth-moment continuation

[Gauss's split chart](https://github.com/eliottcassidy2000/math/blob/abe853df64073e2eec8c13290b031d98588b6bbd/research/roth_dyadic_fourth_full_lift_all_4095_refined_labels_20261215.md) captured 192 of the 256 one-bit refinements over the exceptional coarse label of [Hadamard's width-24 calculation](https://github.com/eliottcassidy2000/math/blob/45093b60dc628f8311dc5fcf4be8251cc593e85c/research/roth_dyadic_fourth_mod64_exact_4095_of_4096_at_24_20261215.md). The remaining 48 above the 15 *reachable* mod-64 labels all have a full continuation, even with any exact first three moments prescribed in the indicated finer residues. The fourth moment still has to obey an additional coupled modulus; this is not independent control of any exact fourth moment with the same lower bits.

## A deeper split does not disturb the four already-given bits

Continue to write R=2U−W, Q=V−2W. A finer label means the tuple (Z mod16,W mod32,R mod64,Q mod128) over the coarse base (8,12,28,12) modulo (4,8,16,32). The exceptional coarse label permits N=4 or 20 odds, and the four-entry parity group is monochromatic mod 4. The two opposite-parity classes are both present. If the short rail already splits mod 8, use Gauss's previous chart. If it is monochromatic mod 8 but already splits mod 16, use the new chart below directly. Otherwise add 8 to **two** of the four short entries. The fine label is unchanged: the change of Z is 16, that of W is 0 mod 32, that of R is 0 mod 64 and that of Q is 0 mod 128. Termwise expansion proves the last three statements because the two entries agree modulo 16 (agreement modulo 8 already suffices for the stated preservation). The short rail now has two entries of each residue mod 16.

Mark one representative of each split short color and one from each long-rail color. The short pair now differs at 2-adic valuation 3; the long pair differs at valuation 1. The following general normalization applies whenever the short difference has finite valuation v≥2.

## General one-rail normalization with a later split

Put s=2^(v+1). Let the four selected inputs move by s h_i, freezing all other sites. The first three normalized rows are ΔZ/s, ΔW/(2s), ΔR/(4s). The fourth provisional row is ΔQ/(8s). For input x their derivative column, before the final normalization, is
```
 (1, x, (3x²−x)/2, (x³−x)/2).
```
The first three rows give an invertible minor mod 2 on the three distinct classes mod 4. Match the fourth row by a linear combination a,b,c of those rows **modulo 2^(v−1)** on three marked entries, one per class. This is possible and unique modulo 2^(v−1). The equation on the fourth entry holds to the same precision because that entry differs from its short-rail mate by a multiple of 2^v and these rational polynomials have denominators at most 2. Define
```
 J=Q−8aZ−4bW−2cR.
```
The actual fourth read is ΔJ/[8s·2^(v−1)]. Its linear coefficient is integral by construction. Its quadratic coefficient is 3x²−1−2b−c(6x−1), which is integral and reduces to a function of parity, so as a value function mod 2 it adds a combination of the first two rows (h²=h there). All its higher coefficients are even. The first three rows have even nonlinear coefficients. The full derivative before removing 2^(v−1) has determinant 3 times the Vandermonde divided by 4, of valuation v−1, because the two same-parity distances contribute v and 1, respectively. After division it is a unit. The mod-2 value matrix is also invertible by the row correction just described. Solving the first bit and applying unit Hensel lifting gives a unique four-marked lift for **every** target with the seed's residues
```
 Z mod s, W mod 2s, R mod 4s, J mod 2^(2v+3).
```
In particular v=3 gives free exact control of the first three in moduli 16,32,64. Once those exact values are chosen, choose any fourth value in the prescribed coupled class mod 512. Its Q residue mod 128 is the original seed's, since the prescribed lower differences make 8aΔZ+4bΔW+2cΔR divisible by 128. No fourth slot is added.

## An exact finite certificate for the finer labels

All four finer residues depend only on the individual entries mod 16. The four Hadamard families, before fixing the long-rail counts, are parametrized by:
- N=4 odds, a (number of 2s mod 4) runs 2,6,10,14,18; b (number of 3s mod 4) is 0 or 4;
- N=20 odds, a=0 or 4; b runs 2,6,10,14,18.

For a given (N,a,b), the counts in classes 0,1,2,3 are (24−N−a,N−b,a,b). Independently in each class r build the additive image of its specified count of copies from r,r+4,r+8,r+12 in the product of cyclic groups of orders 16,32,64,128. Add the four images and filter to the exceptional coarse base. This exhaustive count **without any lifting assumption** finds 240 finer labels, precisely all 16 refinements of each of the 15 earlier reachable labels. The 16 above the impossible lower label are still impossible. See the standalone replay below. The new deeper-split chart gives exact first-three continuation for all of the 240, and includes the 48 for which the v=2 chart did not supply it.

```js
const w=[16,32,64,128], b0=[8,12,28,12], c0=[4,8,16,32];
const key=a=>a.join(",");
const add=(a,b)=>a.map((v,i)=>(v+b[i])%w[i]);
const mon=x=>[x,x*x,2*x**3-x*x,x**4-2*x*x].map((v,i)=>((v%w[i])+w[i])%w[i]);
const zero=[0,0,0,0];
function sum(A,B){
  const m=new Map();
  for(const a of A) for(const b of B){const v=add(a,b);m.set(key(v),v)}
  return [...m.values()];
}
const S=Array.from({length:4},(_,r)=>{
  const step=[r,r+4,r+8,r+12].map(mon), seq=[[zero]];
  for(let j=1;j<=24;j++)seq.push(sum(seq[j-1],step));
  return seq;
});
const out=new Map();
for(const N of [4,20])for(let a=N===4?2:0;a<=24-N;a+=4)
for(let b=N===4?0:2;b<=N;b+=4){
  let V=[zero]; const n=[24-N-a,N-b,a,b];
  for(let r=0;r<4;r++)V=sum(V,S[r][n[r]]);
  for(const z of V)if(z.every((v,i)=>(v-b0[i])%c0[i]===0))out.set(key(z),z);
}
if(out.size!==240)throw Error("wrong finer label count");
const low=Array.from(out.values(),z=>key(z.map((v,i)=>v%(w[i]/2))));
if(new Set(low).size!==15)throw Error("wrong lower label count");
```

This enlarges the actual *local* chart without adding inputs. It does not make width 24 universal, prove that all exact fourth values within a reachable label work, or alter the released Roth rows.
