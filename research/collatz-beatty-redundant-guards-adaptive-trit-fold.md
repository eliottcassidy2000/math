# Beatty-redundant unequal-depth Collatz guards and adaptive exact trit folding

This strengthens the [fixed-depth primitive quotient carrier](https://github.com/eliottcassidy2000/math/commit/8b5c48531c03ffb5cddbfeb5f2216c5062754993) and the [one-trit fold](https://github.com/eliottcassidy2000/math/commit/009db69ac83e8e5f676ccfd36f460ed93d6f2f66). It is an exact compiler simplification, not a pointwise Collatz proof or a new independent density factor.

Let L=log_2 3, delta=log_2(40/39), arrival depth k, total dyadic exponent E, and j<=min(k,R) an inverse competitor length. The conservative guard excludes if a legal inverse word ending at the named residue has cost <=

    B_j(E,k)=E-ceil((k-j)L+delta).

This is exactly 40*2^C*3^(k-j)<=39*2^E. If

    ceil((k-j+1)L+delta)-ceil((k-j)L+delta)=1

then the j-guard is redundant in the presence of the (j-1)-guard (j>=2). Indeed remove the first token of any qualifying j-word: it costs h>=1, so the suffix has cost C-h<=B_j-1=B_(j-1), reaches the very same endpoint, and is legal. This is valid for every residue and E, not only actually reached states. On actual positive orbits, both suffix and full words refer to the same physical endpoint; truncation requires no extra membership hypothesis.

Consequently omit each such j before constructing the guard. The increment lies in {1,2}, never has adjacent 1s (because 2L>3), and has asymptotic frequency 2-L for 1 by telescoping the ceilings. In particular the *largest* j=R is redundant at a fraction 2-log_2 3 of arrival depths. Residue contraction multiplies any difference by 3*2^-h, so a nonredundant R-guard needs only R-1 trits in the preceding stored state. When R is redundant, the previous state needs only R-2 trits, without any one-step mask. After the next evaluation keep the remaining precision required by all later guards: if the largest guard next time is R, the R-2 previous digits have now expanded to R-1 at the next state and exactly suffice. This makes the variable-width compiler lossless, including its integer weights, for a fixed R. It does not permit reconstructing old digits or increasing guard depth arbitrarily later.

For R=14, at arrivals k=21 and 23 the 14th guard is identically redundant. At arrivals k=19,20,22,24 the added last guard lowers the first rejecting E on respectively 29193,12495,15149,27414 of all 3^14 residues, for E<=floor(k L). Thus a blanket 13-trit test is not the same filter; the changing Beatty phase matters. At k=21 separately enumerated all 531441 base residues modulo 3^12, their 3 lifts modulo 3^13, E=20,...,31 and every allowed next token h<=33-E. Every one of these 6377292 base/E combinations had identical first-token pass masks on all three lifts.

## Exact threshold replay

```js
const R=14,Cs=[null];
for(let j=1;j<=R;j++){
 let M=3**j,mod=3*M,H=Math.floor(j*Math.log2(3)),inv=[1];
 for(let h=1;h<=H;h++)inv[h]=inv[h-1]*((mod+1)/2)%mod;
 let C=new Uint8Array(M); C.fill(255);
 function dfs(k,E,B){
  if(k===j){
   let r=(Number(BigInt(M+B)*BigInt(inv[E])%BigInt(mod))-1)/3;
   C[r]=Math.min(C[r],E);return;
  }
  for(let h=1;E+h+j-k-1<=H;h++)
   dfs(k+1,E+h,3*B+2**(E+(h%2?1:2)));
 }
 dfs(0,0,0);Cs.push(C);
}
for(let k=19;k<=24;k++){
 let cap=Math.floor(k*Math.log2(3)),low=new Uint8Array([cap+1]);
 let changes=[];
 for(let j=1;j<=R;j++){
  let C=Cs[j],J=Math.floor(j*Math.log2(3)),req=new Uint8Array(J+1);
  for(let c=0;c<=J;c++){
   let e=0;
   while(39n*2n**BigInt(e)<40n*2n**BigInt(c)*3n**BigInt(k-j))e++;
   req[c]=Math.min(cap+1,e);
  }
  let next=new Uint8Array(C.length),cnt=0;
  for(let r=0;r<C.length;r++){
   let old=low[r%low.length];
   next[r]=Math.min(old,C[r]===255?255:req[C[r]]);
   if(next[r]<old)cnt++;
  }
  changes.push(cnt);low=next;
 }
 console.log(k,changes);
}
```

The long-guard suffix argument also explains why a paired-digit compressing transition should begin with an actual suffix witness rather than independent digit frequencies. Compare [April two-staircase extension](https://github.com/eliottcassidy2000/math/commit/3caa3c6cf42f1386ae2d668d8b5fad95d4607255), where a transitive boundary can be stripped but mixed terms need retaining; [June two-block endpoint ledger](https://github.com/eliottcassidy2000/math/blob/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe/04-computation/collatz_two_block_parallel_s596.py), which retains one common integer carry; and the [joint Pascal radix sieve](https://github.com/eliottcassidy2000/each-problem/commit/c1162388bd1ea5643c753fe506957809034cd14d), whose lowest-digit run is a separate state, not an independent second sample.

The next exact step is a 15-trit guard with 13 or 14 trits stored according to this phase. Its density must be replayed on the original shared carrier, not inferred from the number of states removed.
