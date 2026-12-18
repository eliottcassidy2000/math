# Five-gap atomic sidecars: exact wheel cutoff, deck ambiguity and consecutive-prime scan

December 18, 2026. Following the proof method in [Shaibat, Real degrees in the Selberg class, §§3–4](https://hexagonmath.org/2612.03803v1): the proposed reconstruction treats point evaluations in a Hilbert-space atomic component separately from the almost-everywhere continuous component. The prime-cell reconstruction and Neumann inversion in Proposition 4 use two different scale estimates, and the point at 1 is separately controlled. The proposed fractional-degree Selberg theorem awaits independent specialist verification; nothing below verifies it. We isolate a discrete, exact instance of its distinction between cell summaries and named readings.

Let D be adjacent absolute difference. The depth-four apex of five positive half-gaps is H4(w)=D^4(w). The observed deck contains the first and last half-gap, multiset of *directed* neighboring ordered pairs, and all cell values modulo M. Since D modulo M is not generally a homomorphism for M>2, we explicitly require equal modulo-M input AND output triangle. In the two relevant collision families all changing input cells have a common residue, so every subsequent row is 0 modulo M: the entire residue triangle is indeed identical.

## Classification

A directed deck is a directed multigraph with its Euler trail endpoints named, not merely an unordered frequency. For width five there are only two types that can change the apex, up to renaming symbols, reversing both words and interchanging the words:

    I: a a b c a / a b c a a
    II: a b a c b / a c b a b.

Here a,b,c are distinct. To prove exhaustiveness enumerate the 52 restricted-growth strings of length 5 (first symbol 0; each next symbol at most 1+max earlier). Every other candidate is a permutation of the same symbols with repetitions, and can be tested against the endpoint and edge-multiset key. The complete nontrivial fiber list before relabel/reverse identification is:
- 00010,00100,01000; 00101,01001; 01011,01101 (binary);
- 00110,01100 and 01020,02010 (reversals);
- 00102,01002 and 01121,01211 (same third difference row);
- 00120,01200 (I);
- 01021,02101 and 01202,02012 (II; last pair is the reflected relabeling).
This list can be reproduced by the short enumeration below. Binary words of height gap B have D^4 apex B times endpoint XOR, since (1+z)^4=1+z^4 over F2. In 00102 vs 01002, putting x=|b-a| and z=|c-a| gives identical third row (x,|x-z|); the other third-row case follows similarly. Reversal preserves the apex.

In each apex-changing fiber there are exactly two words, and they differ at all three interior addresses. Thus any one actual interior half-gap suffices, and in a known two-word fiber even one binary comparison with its first candidate is sufficient. With one arbitrary erroneous read and no reread, three such comparisons suffice by majority, and two cannot suffice (the two transcripts have distance two). All three comparisons based on residues alone fail if the symbols are congruent. This is a sharp atomic sidecar, not a smoothing estimate.

For both families equality of the input residues forces a=b=c modulo M. In I put x=|a-b|, y=|b-c|, z=|c-a|. The first difference rows are (0,x,y,z) and (x,y,z,0). In II the rows are (x,x,z,y) and (z,y,x,x). Subsequent D can be evaluated using only x,y,z. In particular equally spaced symbols give identical apices under either family (direct substitution of each permutation of 0,M,2M).

## The 3–5 wheel makes a sharp finite height cutoff

Assume M=2^q, q>=1. A positive half-gap pattern w passes the prime-tuple admissibility wheel iff the six partial sums 0,2w_0,2(w_0+w_1),... omit a residue at each of 3 and 5. For actual primes >5 this is necessary; for a six-point tuple these are the only odd primes that can be completely covered. The prime 2 is handled by an odd starting point.

Let H=max(a,b,c) and describe the sorted three magnitudes as (v,v+xM,v+sM) where v>=1, 1<=x<s. For each family enumerate x, the six permutations, and v mod 15. Apex difference is translation-invariant and homogeneous in M, while wheel tests depend only on v and M mod 15. The minimum peak among admissible pairs with different apices is:

| M mod 15 | Family I | Family II |
|---|---:|---:|
| 1 | 3M+3 | 5M+2 |
| 2 | 3M+3 | 5M+1 |
| 4 | 3M+3 | 5M+2 |
| 8 | 3M+6 | 5M+1 |

Here the minimum refers to **both** patterns individually wheel admissible, not occurrence as actual prime gaps. The finite proof only needs s=2..5. At s=2 neither can change apex. At s=3 the first family has 12 successful (x, v mod15, permutation) triples for each M residue, with minimum v as in the table. At s=4 it has none; no larger span can lower the above minimum (including M=2). The second has no admissible different-apex pair for s=2,3,4, and exactly 16 successful triples at s=5, with minimum v as shown. Any s>=6 costs at least 6M+1, strictly above that minimum. Enumerating v=1..15 is exact as every positive v has one such residue representative. The full check is 4*2*(1+2+3+4)*6*15=7200 tests.

Consequently at M=16 a cap H<=50 gives universal recovery from the summaries for every actual consecutive-prime window starting >5. Family I's first admissible obstruction is at 51: (51,51,3,35,51) versus (51,3,35,51,51), apices 32 and 0. Family II cannot fail until 82: (2,82,2,18,82) versus (2,18,82,2,82), apices 48 and 16. These are normalized half-gaps, so full-gap caps double. By CRT the two starts may be assigned the same residue modulo 2M and individually unit phases at 3 and 5. Admissibility is still not prime occurrence. Under the prime tuple conjecture the patterns occur consecutively by adding separate primes to the progression modulus to force every intermediate non-endpoint composite; this conditional route does not prove occurrence.

At M=8 the first Family-I threshold is 30, and actual consecutive-prime evidence attains it: independently checked by trial division, starts 2,966,407 and 93,853,327 have half-gap tapes (6,30,14,6,6) and (6,6,30,14,6) with depth-four apices 0 and 16 (same starts mod 8, not mod 16). The actual prime lists are (2966407,2966419,2966479,2966507,2966519,2966531) and (93853327,93853339,93853351,93853411,93853439,93853451). This fact was first noticed in the peer work earlier today; the new contribution is the width-five classification and precise wheel thresholds.

## Replay for symbolic classification and wheel cutoff

```js
const d4 = w => {
  while(w.length>1) w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));
  return w[0];
};
const key=w=>[w[0],w[4],...w.slice(1).map((x,i)=>w[i]+":"+x).sort()].join("/");
function words(k,n,p=[],out=[]){
  if(p.length===n){out.push(p);return out}
  for(let i=0;i<k;i++)words(k,n,[...p,i],out);
  return out;
}
for (let A of words(5,5)) {
  if(A[0]!==0||A.some((v,i)=>i&&v>1+Math.max(...A.slice(0,i))))continue;
  const B=words(1+Math.max(...A),5).filter(w=>key(w)===key(A));
  if(B.length>1) console.log(A,B);
}
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const families=[[[0,0,1,2,0],[0,1,2,0,0]],[[0,1,0,2,1],[0,2,1,0,1]]];
function adm(w){
  return [3,5].every(p=>{
    let n=0,s=new Set([0]); for(let a of w){n=(n+2*a)%p;s.add(n)}
    return s.size<p;
  });
}
for(let M of [1,2,4,8])for(let F of families)for(let s=2;s<=5;s++){
  let min=Infinity,count=0;
  for(let x=1;x<s;x++)for(let v=1;v<=15;v++)for(let p of perm){
    const c=p.map(i=>[v,v+x*M,v+s*M][i]);
    const [A,B]=F.map(w=>w.map(i=>c[i]));
    if(d4(A)!==d4(B)&&adm(A)&&adm(B)){min=Math.min(min,v);count++;}
  }
  console.log(M,F[0],s,count,min);
}
```

The finite obstruction reveals exactly what the prime-cell summary forgets. Conditioning on the residue triangle does not repair it: a literal reading at a named interior address must be retained when the wheel admits both Euler trails. The missing arithmetic in Gilbreath is a uniform bound on actual consecutiveness patterns or an invariant allowing a much larger boundary to be reconstructed without all atomic reads.

## Consecutive-prime census through one billion

Two independent segmented sieve passes agree: there are 50,847,534 primes through 10^9; the last is 999,999,937. In all consecutive windows of six odd primes ending below the cutoff, 207 five-half-gap windows have precisely three distinct magnitudes, all congruent modulo 16. There are 59 distinct directed-deck/endpoints keys without imposing any starting residue, 130 with starting prime mod16, and 159 with starting prime mod32. **None of the repeat keys, even without a start-residue constraint, has different apices.** By the classification, this excludes every changing-apex width-five deck collision at precision 16 in this range. It improves the earlier 100-million finite negative census; it is not a claim of infinite nonexistence. The 207 count is the broad candidate filter; some words do not actually admit two trails.

Replay pseudocode (exact integers, segmented sieve as described):

```
for each odd-prime consecutive six-tuple P ending <= 1_000_000_000:
    w = [(P[i+1]-P[i])/2 for i in 0..4]
    if cardinality(set(w)) != 3 or not all(w[i]%16 == w[0]%16): continue
    k = (w[0], w[4], sorted((w[i],w[i+1]) for i in 0..3))
    for mod in [1,16,32]:
        key = (k,P[0]%mod)
        if key in map[mod]: assert map[mod][key] == apex(w)
        else: map[mod][key] = apex(w)
```
Each segment contains two million odd integers. Sieve using all odd primes <=31622; retain the rolling preceding five prime gaps across segment edges. Prime 2 is counted in the prime count but not in the windows.
