# Nonbinary Gilbreath zoom: sharp peak price of three coarse cells, and all-length finite alphabet inverse

From [the nonbinary seam classifier](https://github.com/eliottcassidy2000/abstract-structures/blob/00c1822c13d4742bdb2bfbabe05c46e5a1192578/abstract-concepts/gilbreath-nonbinary-paired-zoom-seam-classifier.md) and its actual-prime counterexamples: exact doubled dynamics alone does not force binary magnitudes. Here we ask the converse *with a bounded raw gap alphabet*. In nonnegative integer tapes g, let D be absolute adjacent difference. A lift of q=(q_0,...,q_(m−1)) is a tape g of length 2m+1 with

    D²g = (q_0,q_0,q_1,q_1,...,q_(m−2),q_(m−2),q_(m−1)).

The raw cap C means every entry of g lies in [0,C]. Translating every gap by one gives the same difference object on positive gaps with range [1,C+1]. This is a bounded integer-alphabet model, not a consecutive-prime realization theorem.

## Sharp three-cell cap

For integers B>=2 and 0<t<B, the exact minimum raw cap permitting q=(B,t,B) is

    C_min = B + min(t, ceil((B−t)/2)).

In particular C=B always fails for this three-cell word. Two arbitrary coarse cells in [0,B] always lift with C=B: use g=(q_0,q_0,0,0,q_1). Thus the first possible equal-cap obstruction occurs at coarse length three.

Proof of necessity. Write C=B+k. It suffices to consider k<B. Write Dg=(b_0,c_0,b_1,c_1,b_2,c_2). At the first maximal seam q_0=B, |b_0−c_0|=|b_1−c_0|=B, so b_0=b_1 because their alternative separation is 2B>C. Both b_1 and b_2, each adjacent to a first-difference entry at distance B, belong to a low class [0,k] or a high class [B,B+k]. The relevant g_3 and g_4 are each within k of an endpoint 0 or C: for a high b=B+u its two raw endpoints are within k−u of boundaries; for a low b=l the adjacent edge has length B+l and the other end of the low edge is within k−l of a boundary, so moving l stays within k. Hence c_1=|g_3−g_4| is either <=k (same endpoint strip) or >=B−k (opposite strips). For a high b_i=B+u the opposite-strip lower bound strengthens to B−k+u, or B−k+2u if both high values equal B+u.

The middle seam either has b_1=b_2 or c_1=(b_1+b_2)/2.
- Equal low b: small c_1 gives t<=k; large c_1 gives t>=B−2k.
- Equal high b: large c_1 gives t<=k by the strengthened bound; small c_1 gives t>=B−k.
- Midpoint: two b values in the same class give t=|b_1−b_2|/2<=k. For mixed b values l and B+u, if c_1<=k then t<=k. Otherwise c_1>=(B−k+u), so (B+u+l)/2>=B−k+u implies t=(B+u−l)/2<=k.
In every case t<=k or t>=B−2k. Rearranging gives k>=min(t,ceil((B−t)/2)).

For sufficiency when k=t, choose pair-constant raw levels B,0,t,B+t (last level unpaired): g=(B,B,0,0,t,t,B+t). Otherwise let k=ceil((B−t)/2) and l=B−k−t in {k−1,k}. Put C=B+k and

    g=(C−l, C, k−l, k, B, B+l, 0).

Its first differences are (l,B+l,l,B−k,l,B+l), hence second differences (B,B,t,t,B). All values lie in [0,C]. These two constructions attain the lower bound. Finite literal DP checks agree at every B<=16 and 0<t<B.

## Arbitrary finite coarse words

Define F(B) as the least raw cap C that lifts *every* finite word over {0,...,B}. The preceding theorem gives

    B + floor((B+1)/3) <= F(B) <= 2B−1  (B>=2).

The upper bound follows by using a pair-constant raw tape: choose successive levels in [0,2B−1], adding the next prescribed q if the present level is <B and subtracting otherwise. Every such move fits, so all coarse words lift. The lower bound maximizes the three-cell price above.

A full subset automaton gives exact all-length thresholds at B=1,...,8:

    F(B) = 1,3,4,6,8,10,12,14.

Thus the 2B−2 pattern holds at B=3,...,8 (not proved for unbounded B). It is not merely testing all words to a fixed length. State (a,b) retains the last two raw entries at an even pair. Reading coarse q, transition to (c,d) iff | |a−b|−|b−c| |=q and | |b−c|−|c−d| |=q. A final q needs only the first equality, with some c. Initial states are all pairs in [0,C]². Reachable subsets give an exact nondeterministic-language determinization. Terminal read rejects iff no pair can accept it. For an efficient all-length audit, retain only inclusion-minimal reachable subsets (antichain): if A⊆B then every transition from A is contained in the same transition from B, so B is redundant for universal acceptance. If a minimal state is replaced by a smaller one, the smaller one and its transitions suffice; after exhaustion, each final retained state has all terminal reads and all transitions contain a retained state. This is an inductive all-word certificate, not a time horizon.

In the cap just below F(B), the following short rejected coarse words certify minimality:
- B2,C2: 2,1,2.
- B3,C3: 3,1,3.
- B4,C5: 4,2,4,4.
- B5,C7: 5,2,5,1,5,3,4,3,5,2,5.
- B6,C9: 4,6,3,6,2,6,3,6,5.
- B7,C11: 4,5,7,4,7,5,7,4,7,4,7,4,7,0.
- B8,C13: 5,7,8,3,8,5,8,5,8,4,8,6,8,3,8,6,8,4,8,6,8,3,8,7,6,8,4,8,3,8.

At positive caps F(B), respectively, the antichain replay processed/inserted counts are 1,3,11,48,62,432,1369,16747 and final minimal-family sizes 1,1,1,2,3,2,3,10. The full unpruned replay independently closes B<=5. The larger thresholds are a finite-state exact certificate via monotonicity, not an infinite-alphabet theorem.

```js
function audit(B,C){
 const n=C+1,N=n*n,all=(1n<<BigInt(N))-1n;
 const tr=Array.from({length:B+1},()=>Array(N).fill(0n)),end=Array(B+1).fill(0n);
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){
  let q=Math.abs(Math.abs(a-b)-Math.abs(b-c)),i=a*n+b;
  if(q>B)continue;
  end[q]|=1n<<BigInt(i);
  for(let d=0;d<n;d++)if(Math.abs(Math.abs(b-c)-Math.abs(c-d))===q)
   tr[q][i]|=1n<<BigInt(c*n+d);
 }
 const Q=[[all,[]]],M=new Set([all]);let seen=1;
 for(let h=0;h<Q.length;h++){
  let [s,w]=Q[h];if(!M.has(s))continue;
  for(let q=0;q<=B;q++){
   if(!(s&end[q]))return {ok:false,w:[...w,q]};
   let t=0n;
   for(let i=0;i<N;i++)if(s>>BigInt(i)&1n)t|=tr[q][i];
   let keep=true;
   for(let a of M)if((a&t)===a){keep=false;break}
   if(!keep)continue;
   for(let a of M)if((a&t)===t)M.delete(a);
   M.add(t);Q.push([t,[...w,q]]);seen++;
  }
 }
 return {ok:true,seen,antichain:M.size}
}
for(let B=1;B<=8;B++){
 const C=[1,3,4,6,8,10,12,14][B-1];
 if(!audit(B,C).ok || (C>0&&audit(B,C-1).ok))throw Error([B,C])
}
```

## Archive paths and next proof obligation

- [S215 persistent paired sources and idempotent gap operators](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session215_exotic_composition_20261107/README.md) require entire marked boundary states for actual physical continuations; here storing the last pair rather than its difference is exactly what permits all-size language inclusion.
- [S227 physical-state hull and gap](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session227_chan_pak_constructions_20261108/README.md) motivates testing bounded physical images, not just the numerical constraints of a quotient cone.
- [THM-5114 compact gap/anchor countermodels](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5114-universal-even-gaps-and-constant-error-anchors-do-not-force-odd-coverage.md) distinguishes all isolated targets and arbitrary concatenations. Every single coarse value and pair fits the raw cap B; a third can already fail.

Next: prove or disprove F(B)=2B−2 for every B>=3. For actual Gilbreath analysis a verified local lower bound on the raw gap range must be combined with true consecutive-prime bounds and incidence of zoom seams; no such all-prime input is inferred from the finite-state inverse.

## Subsequent correction

The conjecture F(B)=2B−2 for every B>=3 is **false**. [Hadamard's exact offline six-set certificate](https://github.com/eliottcassidy2000/math/blob/803b5d83a9f4d6f2667d54c4ff2e22e2c9da2d22/research/hadamard-gilbreath-zoom-counterexample-cap23.md) gives F(13)<=23 and F(B)<=2B−3 on multiples of 13. The exact F(B) results for B<=8 and the three-cell theorem above remain unchanged. The true asymptotic or general formula remains open.
