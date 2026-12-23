# Complete all-lane decimal first-excess location theorem by a finite local repair bank

2026-12-23. This closes the decimal noncentral exclusion at m=19 for every lane count r>=2, improving the billion-lane bound (49716a4701ad42b437605272c8a828b6a77ee778) and Euler's dimer lower comparison (49ab347b75e0504350ee3a02a0f157d4110b3cf5). It uses no enumeration of target words or truncation in r. The only computation is a finite, exact local 5x5 matrix certificate on 180 two-digit targets.

## Transfer matrix for a pair

Keep the marked integer carry range [-2,2] of the previous paper. The fiber sum is the weighted anti-trace of ordinary transitions. For two consecutive decimal positions, collapse the intermediate carry by summing over both digits:
  f(s)=sum_{u,v∈[0,19], u+10v=s} binom(19,u)binom(19,v),
  P_D(c,e)=f(D+100e-c).
Here D=d_i+10d_(i+1) and c,e are the input and output carries. For original digits this equals the two-step transfer since every allowed intermediate state stays in range. The possible sums of two primary (9 or 10) digits are 99,100,109,110. Call D locally forbidden if D+100e-c never takes one of those four values for c,e∈[-2,2].

From the primary-output uniqueness theorem, any noncentral word has an obstruction on one or two named positions. If a position has no primary, join it to a neighbor. In either case the resulting pair has no primary-primary path, and hence its D is locally forbidden. For ordinary pairs D∈[-1,99]. For a pair crossing the reflected seam, rotate the last digit to the beginning and complement the old prefix k_0,...,k_(r−2) by 19−k_i. Do the same to the d digits. This affine bijection on residues and fibers preserves all binomial weights: mod B+1 the weighted sum transforms by −10 times the old sum plus 190(1+10+...+10^(r−2)). The new carries are c_(r−1),c_r,−c_1,...,−c_(r−1); they are still in [-2,2] and obey the reflected boundary. The new first pair has D=d_(r−1)+10(19−d_0)∈[100,209] (allowing d_0=-1). Absence of a primary-primary path is unchanged by the wrap complement. Thus the same bank for D from −1 to 209 covers *all* obstructions, independent of lane count. This includes r=2.

## Exact replacement lemma

For every locally forbidden D in [-1,209], there are integers X,Y in [-150,350], and w∈[0,1024], such that entrywise
  w P_X + (1024−w) P_Y >= 1025 P_D.
The bank has exactly 180 forbidden D. All are certified by the short exact-integer replay below. It requires only the 25 entries of each local matrix, not any exterior statistics.

To apply the lemma, fix every outside digit choice and the named input/output carries on the two-position seam. The exterior contributes a nonnegative weight, independent of the local choice. Replacing D by X or Y means replacing the target by t+(X−D)10^i or t+(Y−D)10^i modulo B+1, in the SAME frame; there is no restriction that the replacement digit sum itself be in the canonical D range. Each compatible local pair contributes to the new fiber, exactly by the displayed integer equation. Distinct exterior contexts and local choices yield distinct full words: for the new unreduced target and the chosen digits the integer wrap j is unique, and the carry recurrence uniquely determines all exterior states. Thus summing the original exterior contexts gives a lower bound for each new full fiber, with no overcount (new contexts may also be available). Taking the convex mixture yields
  (w/1024) F(t_X)+(1−w/1024) F(t_Y) >= (1025/1024) F(t).
Every nonzero locally forbidden fiber therefore has a strictly better target. This is an all-order, globally sound gluing of local comparison matrices; the exterior may be arbitrarily long.

## Exact finite replay

```js
let bin=[1n];
for(let i=1;i<=19;i++)bin.push(bin[i-1]*BigInt(20-i)/BigInt(i));
let f=Array(210).fill(0n);
for(let i=0;i<20;i++)for(let j=0;j<20;j++)f[i+10*j]+=bin[i]*bin[j];
const P=D=>Array.from({length:25},(_,i)=>f[D+100*(Math.floor(i/5)-2)-(i%5-2)]||0n);
const primary=D=>Array.from({length:25},(_,i)=>D+100*(Math.floor(i/5)-2)-(i%5-2)).some(x=>[99,100,109,110].includes(x));
const candidates=Array.from({length:501},(_,i)=>i-150).filter(primary).map(d=>[d,P(d)]);
const W=1024n,certificate=[];
for(let D=-1;D<=209;D++)if(!primary(D)){
 let A=P(D),best=null;
 for(let i=0;i<candidates.length&&!best;i++)for(let j=i;j<candidates.length&&!best;j++){
  let lo=0n,hi=W;
  for(let k=0;k<25;k++){
   let p=candidates[i][1][k]-candidates[j][1][k],q=A[k]*(W+1n)-W*candidates[j][1][k];
   if(p>0n){if(q>0n){let l=(q+p-1n)/p;if(l>lo)lo=l}}
   else if(p<0n){if(q>0n){lo=W+1n;break}let h=(-q)/(-p);if(h<hi)hi=h}
   else if(q>0n){lo=W+1n;break}
  }
  if(lo<=hi)best=[candidates[i][0],candidates[j][0],lo];
 }
 if(!best)throw Error("missing "+D);
 let [X,Y,w]=best,px=P(X),py=P(Y);
 if(!A.some(z=>z>0n)||A.some((z,k)=>w*px[k]+(W-w)*py[k]<(W+1n)*z))throw Error("invalid "+D);
 certificate.push([D,X,Y,w]);
}
if(certificate.length!==180)throw Error("range");
```

I ran this search and independently replayed all 180 returned triples entrywise using exact BigInts. The finite bank is enough because the exterior is never estimated or replaced.

## Consequence

Every maximum at m=19 is central for **all r>=2 in radix ten**. Combine with the all-r central polymer-switch theorem (5c3d29c288bc6f733b9584b4cc4db4102c66c44b): exactly the two alternating central words at odd r, and the 2r central words with one reflected cyclic parity defect at even r, attain the maximum. This is a full all-lane first-excess maximizer theorem in decimal. No claim is made about pi digit frequencies, other m, or other bases until proved separately.

The core idea is reusable: a local convex combination of replacement operators that dominates the forbidden operator is a certificate *against every possible exterior*. The previous single common-cut bound failed at finite cutoff because it estimated the exterior; this one simply retains it. Connections: affine handoff ordering on a fixed seed; the joint mixed-lattice trace missed by individual reductions; and the arithmetic tensor geometry communication bound (a 25-entry interface captures every exterior linear functional). Euler's singleton/dimer model remains useful for actual values and asymptotics, but the local replacement now proves exact location without any lower bound on central mass.
