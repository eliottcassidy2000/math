# Exact short spans for alternating half-gap parity

The [sharp 23-wheel long-run inequality](https://github.com/eliottcassidy2000/math/blob/a7cd04c6ea0e5e9df79cbb755cae60e1b5a72306/research/hardy-gilbreath-alternating-half-gap-wheel-through-23-streaming.md) has an additive loss too large to say anything for short strips. The short regime has a different answer. For 2,4,…,24 alternating half-gap parity bits at primes above 19, the exact minimum spans in the **admissibility relaxation** are

    6, 12, 26, 36, 50, 60, 74, 92, 102, 120, 134, 144.

All twelve are unconditional lower bounds for genuine prime strips. The first four are attained by actual consecutive primes. The last eight are not claimed to be attained unconditionally.

## Exact local scan and why no further prime can raise the relaxed minimum

Keep positive odd wheel survivors p=2j+1 with gcd(p,19#)=1, using a full j-period W=19#=9,699,690 so j mod 2 is retained. For each retained index i, let nextSame(i) and nextOpp(i) be the first later retained indices with the same or opposite j parity. Let A_k(i) and B_k(i) be the end index for k alternating gaps starting with odd or even half-gap parity respectively. Then

    A_0(i)=B_0(i)=i,
    A_k(i)=B_(k−1)(nextOpp(i)),
    B_k(i)=A_(k−1)(nextSame(i)).

For a fixed start and first parity this greedy end is minimal, by induction (a later eligible site cannot beat the earlier one if the remaining desired absolute parities are fixed). For even k, reversing a reflected strip interchanges start parities and leaves the candidate spans unchanged, so the A side suffices. The period contains 3,317,760 candidates. Padding with 1000 retained indices is enough: any omitted endpoint would already have span greater than 2000, whereas the table has explicit spans at most 144. The table counts starts at the 19-wheel minimum for the first-odd orientation and gives one optimum offset list for each k:

    k  span   starts   offsets
     2    6   286720  0,2,6
     4   12    32256  0,2,6,8,12
     6   26     6720  0,2,6,8,12,18,26
     8   36     9900  0,2,6,8,12,26,30,32,36
    10   50     4128  0,2,6,8,12,26,30,32,36,42,50
    12   60     1984  0,2,6,8,12,26,30,32,36,42,50,56,60
    14   74      120  0,2,6,12,20,26,30,32,44,50,54,56,60,62,74
    16   92       40  0,2,6,12,20,26,30,32,44,50,54,56,60,62,74,84,92
    18  102      616  0,2,6,8,12,18,26,32,36,42,50,56,68,78,86,92,96,98,102
    20  120     1388  0,2,6,12,20,26,30,32,36,50,54,56,60,74,86,96,104,110,114,116,120
    22  134      292  0,2,6,12,20,26,30,32,36,50,54,56,60,74,86,96,104,110,114,116,120,126,134
    24  144      146  0,2,6,12,20,26,30,32,36,42,50,56,60,74,86,92,104,110,114,116,120,126,134,140,144

All lists avoid a full residue cover modulo each prime through 19 because of the marked wheel coordinates (subtracting the start just rotates each residue set). For k≤20, there are at most 21 offsets, hence any larger prime is automatic. For k=22 and 24, the displayed witnesses use respectively 20 and 19 classes modulo 23. Every prime after 23 is then automatic. In particular these minima are stable on *every* larger prime wheel when the read asks only for an increasing retained subsequence, not for successive survivors.

## Actual attainment and conditional attainment

Independent ordinary sieving of the indicated short windows gives the complete prime lists

    37 41 43
    97 101 103 107 109
    266663 266671 266677 266681 266683 266687 266689
    2674513 2674517 2674523 2674531 2674537 2674541 2674543 2674547 2674549.

Their gaps alternate with first-even half-gap; reversal symmetry was used only for the lower bound on the wheel, not to assert a reflected prime strip. The second example places 101,103,107,109 inside a shortest four-gap alternating strip; the sequence does not infer the primality or placement of any other numbers.

The [Hardy–Littlewood admissible-tuple hypothesis](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2014.2/ICM2014.2.pdf#page=583), stated for admissible linear forms, implies all twelve minima recur on **consecutive** primes. For each unwanted odd integer offset b within the candidate strip choose a different guarding prime p_b larger than the span and the number of desired offsets. Impose x≡−b mod p_b and x≡0 mod 4. These are compatible by CRT and the guard cannot kill a selected offset. On translating through that arithmetic progression, the resulting forms Q t+x₀+h_i are admissible: primes dividing Q never kill a selected site, and at primes not dividing Q the original offset set is admissible. The tuple hypothesis produces infinitely many selected-prime shifts, and all other positions are composite for large shifts by the guards and parity. For any even k beyond the table, choose a fresh admissible pattern of the desired parity first by CRT (put all offsets at one residue modulo the small odd primes); the same argument implies arbitrarily long true alternating runs conditionally, **not** a uniform upper bound.

The construction draws on three distinct mechanisms: the [periodic parity reset](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) supplies the interior guard construction but cannot supply primes; the [old 101/103/107/109 structure](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-induced-eight-cycle-sharp-gap-cap-122.md) separates labelled gaps from a full consecutive window; the [four-state defect wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/4edc52fc179ef55b1db82f6c8edfe275195b29e2/abstract-concepts/half-gap-wheel-defect-frontier-four-state-lap-transfer.md) prices long-run density rather than a best finite prefix. In particular one may use the [two-deletion repair per mismatch](https://github.com/eliottcassidy2000/abstract-structures/blob/6815dfddd89c26d37d52da1b187b521b133c9353/concepts/exact-vs-noisy-traces/weighted-four-phase-wheel-matcher.md) to lower-bound the span of a defective strip by the table whenever its leftover length is in range. That deletes vertices and does not preserve the full integer apex.

## Replay

```js
const replay = () => {
const W=9699690;
const R=[];
for(let j=0;j<W;j++){
 const p=2*j+1;if(p%3&&p%5&&p%7&&p%11&&p%13&&p%17&&p%19)R.push(j);
}
const M=R.length, L=M+1000;
const P=new Int32Array(L), same=new Int32Array(L),opp=new Int32Array(L);
for(let i=0;i<L;i++)P[i]=R[i%M]+Math.floor(i/M)*W;
let last=[-1,-1];for(let i=L-1;i>=0;i--){const c=P[i]&1;same[i]=last[c];opp[i]=last[1-c];last[c]=i;}
let a=new Int32Array(L), b=new Int32Array(L);
for(let i=0;i<L;i++)a[i]=b[i]=i;
const best=[];
for(let k=1;k<=24;k++){
 let A=new Int32Array(L),B=new Int32Array(L);let m=Infinity,bestj=-1, ways=0;
 for(let i=0;i<L;i++){
  A[i]=opp[i]<0?-1:b[opp[i]];B[i]=same[i]<0?-1:a[same[i]];
  if(i<M&&k%2===0&&A[i]>=0){let t=P[A[i]]-P[i];if(t<m){m=t;ways=0;bestj=i;} if(t===m)ways++;}
 }
 if(k%2===0){let word=[2*P[bestj]+1],j=bestj;for(let l=0;l<k;l++){j=l%2===0?opp[j]:same[j];word.push(2*P[j]+1);} best.push([k,2*m,ways,word]);}
 a=A;b=B;
}
return [M,best];
};
console.log(replay());
```
