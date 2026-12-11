# A nine-vertex Rule 30 gate, read by Hamilton-path count modulo four

2026-12-11. Procedural archive draw S122/S247/S134, taking [S247's marked interface](session247_metagraph_weave_20261110/marked/PROOF.md) as the mechanism. The gate is an explicit finite tournament construction, not an identification of the bare four-vertex tile, not a static realization of a whole evolving cone, and not a solution of any Rule 30 prize problem or Chan–Pak.

## The gate

Use an apex r and three blocks of sizes 2,3,3 named X,Y,Z. Every block starts in the transitive order with larger labels pointing to smaller. Its bit reverses the arc between local labels 0 and 1. These labels are consecutive in the transitive order; the alternative is still transitive, so the block's entire unmarked path-cover profile is unchanged. Between blocks give the uniform orientations X→Z→Y→X. In each block r beats only vertex 0 and loses to its other vertices. Thus all eight tournaments are strong, and changing one input flips exactly one physical internal arc.

The exact Hamilton-path counts (X bit low in the index) are
```
[1765,1799,1955,2005,1943,1985,2155,2213].
```
Therefore (H−1)/2 mod 2 is precisely x XOR (y OR z). The read is by the scalar H, intrinsically defined on an unlabelled tournament; the apex is fixed in the construction but does not need to be supplied to the decoder.

**Minimal in this model.** Require exactly one exceptional apex, exactly three independently switched nonempty blocks, a fixed uniform quotient tournament, and one literal internal arc flip per input preserving its block's full profile. At most eight vertices means block sizes (2,2,2) or (2,2,3) up to ordering. Size-two pairs normalize to masks 0/1; the only profile-preserving, single-flip moves on three vertices exchange consecutive vertices in a transitive order, so normalize to 0/1 or 0/4. (A single flip of a three-cycle changes it to a transitive triangle.) The apex must have a nontrivial cut in every block, else that input is invisible by isomorphism. There are then 64 and 384 cut/quotient choices respectively. Exact DP excludes both sizes, allowing either residue-bit output convention and any of the three choices of the XOR input. The nine-vertex witness attains the minimum. More apices, jointly encoded inputs, or nonuniform interblock arcs are different models.

## Higher time: a residue-bit versus connector budget

For any S247 architecture with q exceptional vertices, independently variable modules of equal cover profiles, and fixed arcs outside the modules, its queried count H is an integer multilinear polynomial in the bits of degree at most 2q. Indeed, in the Hamilton-path skeleton at most 2q modules can touch an exceptional vertex; the other modules contribute only their common unmarked profile. All tournament counts H are odd, so Q=(H−1)/2 also has integer Boolean-cube coefficients (by Möbius differences) of degree at most 2q.

Suppose an arbitrary Boolean decoder sees only H modulo 2^a, a>=1. It sees Q modulo M=2^(a−1). On those residue classes any Boolean function is a linear combination mod 2 of the Newton functions binomial(Q,k), k=0,...,M−1: the value matrix at 0,...,M−1 is unit triangular. Each Newton function is M-periodic modulo 2 by Vandermonde, since the intermediate binomial coefficients of M are even. Substitution of Q makes a rational polynomial of degree at most 2q*k; Boolean multilinearization gives integer coefficients because the values are integers. Therefore the decoded bit has F_2 degree at most
```
2q (2^(a−1)−1).
```
For several independent count channels with connector budgets q_i and moduli 2^(a_i), any joint Boolean decoder has degree at most 2*sum_i q_i(2^(a_i)−1), by the product Newton basis. This is an obstruction for fixed interfaces, not for adaptive arithmetic using the raw counts.

For comparison, the [known arbitrary-input Rule 30 degree theorem](https://github.com/fractastical/morpholib/blob/main/docs/RULE30_PRIZE_STATUS_AND_GAPS.md#problem-3-does-computing-c_t--a_t0-require-at-least-omegat-operations) gives degree 2T−1 after T>=3 layers. Hence a single mod-four count channel needs at least T marked vertices to decode that output; a single mod-eight count channel needs at least ceil((2T−1)/6). The exact degree here is an inherited input, independently checked by ANF through T=11. A shorter self-contained lower bound is degree at least T+1: the rightmost causal bit is influential exactly on the T zero guards along its extreme path. After fixing their opposite-parity inputs, left permutivity and distinct triangular pivots select exactly one assignment of those T guards' pivot bits. The rightmost derivative is that singleton indicator, of degree T, so the output degree is at least T+1. Either obstruction concerns arbitrary encoded input, not the fixed unit seed.

The factor 2^(a−1)−1 in the general composition inequality is sharp for unrestricted integer cube polynomials: take Q to be a sum of M−1 monomials on disjoint d-element sets, and decode binomial(Q,M−1) modulo 2. The result is a single monomial of degree d(M−1). This arithmetic example does not claim physical tournament realizability of all those sharp cases.

## An actual odd-prime contrast from S247

S247's seven-vertex affine charge-free construction has only one exceptional root at any cube dimension k. Reduce its increment formula (6) modulo 3: the last increment is zero, and each of the first k−1 increments is the same nonzero value, 101^(k−2) modulo 3 (661=1 and 1623=0 modulo 3). Thus testing H modulo 3 for equality to its all-zero baseline reads whether the Hamming weight on the first k−1 actual switched arcs is 0 modulo 3. Take k−1=2^m. The top ANF coefficient is the parity of sum_{s=0 mod 3} binomial(2^m,s), which is one: only s=0 and s=2^m survive mod 2 and the latter is not a multiple of 3. This gives physically realizable unbounded Boolean degree from *one* apex and *one* fixed odd-prime residue. Any uniform connector-versus-Boolean-degree bound of the above sort really uses the dyadic modulus.

## Direct gate and minimality replay

```js
function count(n,r){
 const N=1<<n,dp=new Float64Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1){let d=dp[s*n+i];if(!d)continue;for(let u=r[i]&~s;u;u&=u-1){let a=u&-u,j=31-Math.clz32(a);dp[(s|a)*n+j]+=d;}}
 let a=0;for(let i=0;i<n;i++)a+=dp[(N-1)*n+i];return a;
}
function board(sizes,masks,ports,quo){
 const N=sizes.reduce((a,b)=>a+b,0)+1,r=Array(N).fill(0),st=[0,sizes[0],sizes[0]+sizes[1]];
 function arc(a,b,f){if(f)r[a]|=1<<b;else r[b]|=1<<a;}
 for(let h=0;h<3;h++)for(let i=0,k=0;i<sizes[h];i++){
  arc(N-1,st[h]+i,ports[h]>>i&1);
  for(let j=i+1;j<sizes[h];j++,k++)arc(st[h]+i,st[h]+j,masks[h]>>k&1);
 }
 for(let a=0,u=0;a<3;a++)for(let b=a+1;b<3;b++,u++)for(let i=0;i<sizes[a];i++)for(let j=0;j<sizes[b];j++)arc(st[a]+i,st[b]+j,quo>>u&1);
 return {N,r};
}
function trial(sizes,ps,ports,quo){
 return Array.from({length:8},(_,x)=>{
  const z=board(sizes,ps.map((v,i)=>v[x>>i&1]),ports,quo);
  return count(z.N,z.r);
 });
}
const target=(x,p)=>(x>>p&1)^Number(Boolean(x&(7^(1<<p))));
const good=(T,p)=>T.every((v,x)=>
 ((((v-1)>>>1)^((T[0]-1)>>>1))&1)===target(x,p));
const w=trial([2,3,3],[[0,1],[0,1],[0,1]],[1,1,1],2);
if(w.join()!=="1765,1799,1955,2005,1943,1985,2155,2213"||!good(w,0))
 throw Error("witness");
let no=[0,0];
for(let k=0;k<2;k++){
 const z=k?3:2;
 for(const m of (k?[1,4]:[1]))for(let q=0;q<8;q++)
 for(let a=1;a<=2;a++)for(let b=1;b<=2;b++)for(let c=1;c<(1<<z)-1;c++){
   const t=trial([2,2,z],[[0,1],[0,1],[0,m]],[a,b,c],q);
   if([0,1,2].some(p=>good(t,p)))throw Error("smaller gate");
   no[k]++;
 }
}
if(no.join()!=="64,384")throw Error(no);
```

## Capturing a whole row block costs more than capturing one cell

If the same residue channels decode n consecutive arbitrary-input outputs after T layers, put d_T for the degree of the single-cell output. The constraints strengthen to
```
sum_i (a_i−1) >= n,
2 sum_i q_i (2^(a_i−1)−1) >= n−1+d_T.
```
The first inequality is capacity alone: Rule 30 is left permutive, so any output word is attained by solving its n leftmost pivots right-to-left after fixing the other input bits. The tuple of residues has at most 2^sum(a_i−1) values. For the second, compose the joint decoder with AND of its n outputs. Number the outputs starting with 0 and their distinct leftmost ancestral inputs x_0,...,x_(n−1). A Boolean difference in x_0 removes the first output factor from their product, since it alone depends on that bit and is permutive in it. Repeating with x_1,...,x_(n−2) leaves the last output, of degree d_T. The original product therefore had degree at least n−1+d_T. Apply the residue-channel upper bound. In particular the self-contained rightmost-guard proof already gives a required degree budget n+T, without the exact external degree theorem. This is an obstruction to fixed-H residue decoders of full row blocks, not to tournament encodings that retain the individual physical arcs.
