# Smaller replacement labels and an exact Gilbreath ledger interval

[Higher-terminal aliases](https://github.com/eliottcassidy2000/math/blob/8bcb7dc0e1278929da6d5ccfab2886dbfdd66c9f/research/littlewood-gilbreath-last-label-mod4-bounded-alias-cutoffs.md) do not behave symmetrically with lower ones. For each true leading prime endpoint p from 13 through 139999, hold the prime prefix through its predecessor q fixed. Allow any integer x strictly between q and p with x≡p mod 4; such a replacement is necessarily composite. **All 25,804 choices preserve every mod-4 cell, the mixed-parity ledger, and the true apex 1.** They occur at 9,796 of the 13,005 endpoints. At mod 8, 2,529 of 10,048 candidates retain the stronger ledger, and all have apex 1. At mod 16, 334 of 2,868 do. This is finite and concerns lowering one address inside its actual consecutive-prime gap, not editing the interior or replacing several labels.

## Exact progression at arbitrary dyadic precision

Fix the old right diagonal, true moving predecessor values, and a power of two M>=4. Begin with candidate labels in one progression x≡p mod M and any possibly unbounded interval. At each gate keep the progression of current possible values satisfying the entire earlier ledger. Subtract the fixed driver b. With true difference d, all candidate differences are d mod M. If 2d is nonzero mod M, there is exactly one compatible sign: clip to that half-line, then reflect if negative. If 2d is zero mod M, the sign is invisible to the residue; unless an independent mixed mark fixes it, fold the progression by absolute value. Its two halves then have the same residue, and each starts at the smallest available nonnegative representative when it crosses the fold, so the output has no holes. A mixed comparison mark simply adds the corresponding half-line constraint. Hence the attainable final apices (not the multiplicities of individual starts) are exactly one progression, or empty. A rigid negative gate eventually bounds the upward half-line, recovering the principle in the [first rigid gate cutoff](https://github.com/eliottcassidy2000/math/blob/b91006b4dced5e87758606c4be82494bad4d5b5a/research/cauchy-gilbreath-first-rigid-gate-mod8-terminal-alias-cutoff.md). No inferential step treats equal residues as equal heights.

For the leading prefix, the first gate has two odd inputs, the intermediate moving gates have two even inputs and only the final gate is mixed (for p>=13); there its fixed driver is 1, as independently verified by the true trace in the replay. Counting each actual replacement separately, rather than multiplying image interval lengths, gives the census above. Translation and changing any earlier address fall outside this setup; in particular it does not contradict the [full-sign interior aliases](https://github.com/eliottcassidy2000/math/blob/fcc46c297746cc0b2842da0b9b1ee0ad7b13e5a2/research/gilbreath-actual-full-sign-chamber-prime-height-aliases.md).

## Independent replay of replacement multiplicities

```js
const top=139999,s=new Uint8Array(top+1);
for(let p=2;p*p<=top;p++)if(!s[p])for(let j=p*p;j<=top;j+=p)s[j]=1;
let A=new Int32Array(14000),B=new Int32Array(14000),n=1,q=2;A[0]=2;
const tested=[0,0,0],pass=[0,0,0],endpoints=[0,0,0];
let rows=0;
for(let p=3;p<=top;p+=2)if(!s[p]){
 let v=p;B[0]=p;
 for(let j=0;j<n;j++){const d=v-A[j];v=d<0?-d:d;B[j+1]=v;}
 if(p>=13){
  if(v!==1||A[n-1]!==1)throw Error("leading wall");
  rows++;
  for(let k=0;k<3;k++){
   const M=4<<k,before=pass[k];
   for(let x=p-M;x>q;x-=M){
    tested[k]++;let z=x;
    for(let j=0;j<n;j++){
     if(z===B[j]){z=B[n];break;}
     if(j===n-1&&(z>A[j])!==(B[j]>A[j])){z=-1;break;}
     const d=z-A[j];z=d<0?-d:d;
     if((z-B[j+1])&(M-1)){z=-1;break;}
    }
    if(z>=0){pass[k]++;if(z!==1)throw Error([q,p,x,z]);}
   }
   if(pass[k]>before)endpoints[k]++;
  }
 }
 [A,B]=[B,A];q=p;n++;
}
if(rows!==13005||String(tested)!=="25804,10048,2868"||
 String(pass)!=="25804,2529,334"||String(endpoints)!=="9796,2135,330")throw Error("census");
```

The three retained marks are a [named local fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md), the [gap cap and input admissibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md), and the [independent height interval](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md). This proves no global gap cap or Gilbreath first-hit estimate.
