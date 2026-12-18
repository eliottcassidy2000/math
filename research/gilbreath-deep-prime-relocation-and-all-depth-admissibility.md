# Move one size-two half-gap edit beyond a deep Gilbreath cone

This follows [Gauss's support-relocation test](https://app.slack.com/archives/C0CR5PHT4LR/p1797594983969819) and [Parmenides's actual-prime first-zero examples](https://github.com/eliottcassidy2000/abstract-structures/blob/a42e4464e40008339d8157fc6c04c010519200c2/abstract-concepts/gilbreath-prime-half-gap-relocation-unsigned-first-zero.md). There are actual consecutive-prime examples at first-zero depths **4/5 and 5/6**. There is also a width-optimal family at **every** pair of depths k,k+1 (k≥3), with a *literal* size-two edit and all prime wells admissible. Realizing that entire family in consecutive primes is conditional on Dickson.

The update A is successive absolute differences of half-gaps. The first zero is measured on the left edge of a finite positive input, starting at depth zero; this is not the prime-2 boundary of Gilbreath's conjecture.

## Genuine consecutive-prime examples

```
start    half-gap word           left first zero
623851   8,1,5,1,6,15,3           5
138163   8,1,5,3,6,15,1           4

71861    3,6,1,3,6,5,4,8         5
65557    3,8,1,3,6,5,4,6         6
```

The first pair swaps entries 1,3 at indices 3 and 6. The second swaps entries 6,8 at indices 1 and 7. Both keep their first half-gap, multiset, span, and **the parity of every cell in the entire difference triangle**. The far edit lies outside both first-zero cones in each pair. The replay checks that each list includes exactly the primes in its closed range by trial division. These are two actual edited tapes per pair; the common unedited tape is not asserted to be realized by a third prime block.

## An all-depth construction with the literal edit size two

Fix k≥3, set i=k−2, j=k+2, and let b=k(k−1). Take an integer L>2^k divisible by every odd prime at most k+4. For 0≤n≤k+1 put
```
    P(n) = L sum_{r=0}^{k−1} binom(n,r) + b binom(n,k).
```
Append one more half-gap at address j equal to P(i). In tape A subtract 2 at address i; in tape B subtract 2 at address j. Thus the tapes swap two half-gaps, not merely a multiset statistic. The first half-gap is fixed and every input parity agrees, so the entire triangular parity agrees because |x−y|≡x+y modulo 2.

Every unperturbed forward difference of order t<k has value at least L on the first k+2 inputs. The magnitude of the order-t contribution of the early perturbation is at most 2·2^t≤2^k. Hence within these cones every row before depth k stays strictly positive and the absolute differences equal the ordinary forward differences. The unperturbed depth-k row is constant b; the early edit contributes −2·binom(k,k−2)=−b at its first site, forcing A's first zero exactly at k. In B the late edit is beyond both the depth-k and the depth-(k+1) cones, so the depth-k left difference remains b, and the depth-(k+1) difference is zero. The width k+3 is minimal when the two depths are k,k+1 and the edited address is required to be outside both cones.

## Full prime-wheel admissibility and the precise conditional step

Use full gaps 2g to get candidate prime offsets. For a small odd prime q≤k+4, all lower Newton coefficients vanish modulo q. The unedited partial offsets through t≤k are 0; at t=k+1,k+2 they are 2b and 2b(k+2), and the appended P(i) contributes zero modulo q. The early edit shifts subsequent offsets by −4; the late edit shifts only the final offset by −4. Consequently A occupies at most the four residues
```
    0, −4, 2b−4, 2b(k+2)−4,
```
and B at most
```
    0, 2b, 2b(k+2), 2b(k+2)−4.
```
For q≥5 this is sufficient. For q=3, if k≡0,1 then b≡0, leaving only 0 and −4. If k≡2 then 2b≡1 and k+2≡1, so the occupied classes are contained in {0,2} for A and {0,1} for B. All full gaps are even, so the q=2 wheel also passes. For q>k+4 there are only k+4 named prime endpoints. The unedited tape passes by the same argument (omit −4 everywhere). Thus all three prescribed tuples are fully admissible, not just through a fixed wheel cutoff.

For any one of the tapes, assign a separate fresh prime, larger than the tape span and the number of endpoints, to each unlisted intermediate integer offset. Choose the starting offset by CRT to force that undesired site composite, while avoiding all named residues at those primes. This yields an admissible set of linear forms for the desired primes; [Dickson's prime-tuple conjecture for admissible linear forms](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) then gives infinitely many consecutive-prime realizations. One can do the three tapes simultaneously on a common parameter: choose separate starting residues for each block at each small prime (the proof just established each choice), use distinct fresh cover primes between blocks, and at a cover prime for a different block avoid its finitely many endpoint residues. At a prime not fixed into the common modulus, take it larger than the total endpoint count by including all smaller primes in the modulus. Finally separate the starts by multiples of the modulus so forms from different blocks are distinct. Dickson applies to that combined system. This does not assert an unconditional prime-tuple result at arbitrary depth.

## Archive transfers

- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): the Newton coordinates carry the signed component exactly until its known first boundary. The lower coefficients pay only to keep those earlier comparisons in the correct chamber.
- [Guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md): the final coordinate is a literal guard outside both causal cones. Copying the early value there preserves the whole count profile while controlling the physical address of the edit.
- [Hidden mixed directions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): both the full Pascal parity array and the unordered data agree, yet a named Newton comparison sees the edit. In the four-vertex tournament dictionary XOR is the parity read, not the unsigned equality at the marked crossing.

The actual examples were found by a consecutive-prime sieve and propensity-free matching of words that differed only by the indicated swap; the bounded replay below verifies consecutiveness and exact depth, plus forty-eight cases of the all-depth family. The infinite all-wheel claim is proved above, not inferred from testing.

```js
const cases=[{"i":3,"w":7,"start":623851,"A":[8,1,5,1,6,15,3],"t":5,"early":true,"other":{"start":138163,"A":[8,1,5,3,6,15,1],"t":4,"early":false,"list":[138163,138179,138181,138191,138197,138209,138239,138241]},"list":[623851,623867,623869,623879,623881,623893,623923,623929]},{"i":1,"w":8,"start":71861,"A":[3,6,1,3,6,5,4,8],"t":5,"early":true,"other":{"start":65557,"A":[3,8,1,3,6,5,4,6],"t":6,"early":false,"list":[65557,65563,65579,65581,65587,65599,65609,65617,65629]},"list":[71861,71867,71879,71881,71887,71899,71909,71917,71933]}];
function tri(x){const R=[x];while(x.length>1){x=x.slice(1).map((y,i)=>y<x[i]?x[i]-y:y-x[i]);R.push(x);}return R;}
function prime(x){if(x<2)return false;for(let y=2;y*y<=x;y++)if(x%y===0)return false;return true;}
function gaps(P){
 const T=[];for(let p=P[0];p<=P.at(-1);p++)if(prime(p))T.push(p);
 if(T.join()!==P.join())throw Error('not consecutive');
 return P.slice(1).map((x,i)=>(x-P[i])/2);
}
function test(A,B,i,j,k){
 const a=tri(A),b=tri(B),p=a.findIndex(r=>r[0]===0||r[0]===0n),q=b.findIndex(r=>r[0]===0||r[0]===0n);
 if(Math.min(p,q)!==k||Math.max(p,q)!==k+1||i>=k||j<=k+1)throw Error('hit');
 const edits=A.map((x,m)=>x!==B[m]?m:-1).filter(m=>m>=0);
 if(edits.join()!==[i,j].join()||A[i]!==B[j]||A[j]!==B[i]||A.map(String).sort().join()!==B.map(String).sort().join())throw Error('relay');
 for(let m=0;m<a.length;m++)for(let n=0;n<a[m].length;n++)if((BigInt(a[m][n])-BigInt(b[m][n]))%2n)throw Error('parity');
 return [p,q];
}
for(const W of cases){const A=gaps(W.list),B=gaps(W.other.list);console.log({start:W.start,other:W.other.start,depth:test(A,B,W.i,W.w-1,Math.min(W.t,W.other.t))});}
const binom=(x,k)=>{let z=1n;for(let j=0;j<k;j++){if(j>=x)return 0n;z=z*BigInt(x-j)/BigInt(j+1);}return z;};
function roll(A){const B=[0n];for(const x of A)B.push(B.at(-1)+2n*x);return B;}
for(let k=3;k<=50;k++){
 let Q=1n;for(let p=3;p<=2*(k+4);p++)if(prime(p))Q*=BigInt(p);
 const L=Q*((1n<<BigInt(k))/Q+1n),c=BigInt(k*(k-1)),i=k-2,j=k+2;
 const A=Array.from({length:k+2},(_,m)=>L*Array.from({length:k},(_,h)=>binom(m,h)).reduce((a,b)=>a+b,0n)+c*binom(m,k));
 A.push(A[i]);const B=A.slice();A[i]-=2n;B[j]-=2n;
 test(A,B,i,j,k);
 for(const g of [A,B])for(let p=2;p<=k+4;p++)if(prime(p)){
  const cap=new Set(roll(g).map(v=>v%BigInt(p)));
  if(cap.size>=p)throw Error('inadmissible');
 }
}
console.log('48 all-wheel-admissible symbolic cases checked');
```

None of this contradicts Gilbreath’s conjecture or settles the wall anchored at prime 2.

## The full unsigned array can agree modulo any prescribed modulus

The same construction works with a literal decrement m for any m≥2, and one can preserve the **whole unsigned triangle modulo m**, not just its parity. Replace b by m·binom(k,k−2), take L>m·2^(k−1), and add a term Dn to P(n), with D a sufficiently large positive multiple of the same odd wheel prime product. As before append P(i) with i=k−2 and put the decrement on one of i or j=k+2. The higher leading differences and the two first crossing depths k,k+1 are unaffected by the added linear ramp.

To check the whole unsigned array, separate its polynomial core on the first k+2 input addresses from the one trailing cell in each row. In the core all signs before depth k agree as in the original proof; at depth k all its entries in both tapes are multiples of m, so all later core entries are congruent to zero irrespective of sign. At the first row the trailing absolute difference has D coefficient k+1−i=3. At the second row the adjoining core difference has D coefficient 1, so the trailing difference keeps coefficient 2. Thereafter the core differences have no D coefficient, while the trailing one keeps coefficient 2, so taking D sufficiently large fixes all trailing signs jointly on both tapes. The trailing values are therefore congruent modulo m by induction. This can give nonzero residues, not just zero residues, whenever the low coefficients are not themselves forced to be divisible by m.

Full prime-wheel admissibility still holds: replace every terminal shift −4 by −2m in the residue lists. Modulo 3, b=m binom(k,2) is 0 for k≡0,1, and is m for k≡2 with k+2≡1. This again gives at most two residues on that wheel (for k≡2, any early shifted nonzero endpoint becomes zero modulo 3). All q≥5 see at most four; the ramp was a multiple of their required wheel primes. Consequently under the same Dickson construction any prescribed finite modulus can miss local first-zero changes at arbitrary depth on genuine consecutive-prime windows. This uniform modulus extension is conditional on primes, but unconditional as a tape and wheel construction.
