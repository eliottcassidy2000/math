# A cut pentagon prices cooperative marks in a two-height prime band

Use two half-gap heights L and L+3, with L a positive multiple of 3. Let n be the number of gaps, m the number of upper marks. Write L=3h, so after dividing the prime offsets by 6 the two step sizes are h and h+1. For n≥2 the half-gap apex is 3 exactly when the Lucas-selected upper marks have odd count. At n a power of two this is simply m odd.

## Walk bound

If p=2h+1 is prime and p>3, any admissible word in this band satisfies

    |2m−n| ≤ p−2.

In fact the same inequality holds on every subinterval. In the p-wheel the normalized steps are +h and −h. Multiplying by h^{-1} makes these unit moves on a cycle. Choose a residue missed by *all* the endpoints and cut there. The path lifts to the integer interval of p−1 remaining labels. Its signed displacement is the actual difference between the counts of the two moves, not merely a congruence. This gives the inequality on the whole path and every subpath. For actual prime endpoints greater than p the omitted residue is known (the one mapping to zero for the chosen root). More generally an odd prime cutoff missing several sites replaces p−2 by the longest remaining component's diameter. Distinct integer word heights are not being identified with modular residues.

## Smallest absolute span at width 32

At n=32, the least admissible baseline L of a width-three height band producing apex 3 is 6, as the [multiple-mark audit](https://github.com/eliottcassidy2000/math/blob/0c30258fe2108703e8099e115bdd5f30d0c60a01/research/gilbreath-width-three-band-multiple-marks-beat-primorial.md) shows. At L=6, p=5 and the cut pentagon forces |2m−32|≤3. Odd carry then permits exactly 15 or 17 upper marks; neither a sparse single pulse nor a large imbalance can attain the frontier. Consequently the absolute ordinary span 2Ln+6m is at least **474**. The word 00010111001011000101110010010101 has 15 marks and reaches this bound, passing every prime wheel. Larger baselines that admit heat start at L=9, already giving span at least 576 without any upper marks. Thus **474 is the global minimum** over all integer baselines and admissible width-three words at width 32; it is not an actual 33-prime-block claim.

On the 6/9 half-gap band there are 422 oriented admissible hot words of span 474, and 66 of span 486. Each reversal has the same truth value at width 32; no palindrome has an odd number of upper marks at even width, so the counts up to reversal are 211 and 33. A full wheel test suffices through 31 (33 endpoint sites); for odd primes dividing 6 the offsets are constant. The following independently reproduces the counts, using normalized offsets to avoid large residues.

```js
const P=[5,7,11,13,17,19,23,29,31];
const full=P.map(p=>(1n<<BigInt(p))-1n), count={};
function visit(i,x,a,m){
 if(i===32){if(m&1) count[m]=(count[m]||0)+1;return;}
 for(let b=0;b<2;b++){
   const y=x+2+b, next=a.map((v,j)=>v|1n<<BigInt(y%P[j]));
   if(next.every((v,j)=>v!==full[j]))visit(i+1,y,next,m+b);
 }
}
visit(0,0,P.map(()=>1n),0);
if(JSON.stringify(count)!=='{"15":422,"17":66}')throw Error(JSON.stringify(count));
```

An actual, shorter hot window in the same band is 2815247,2815259,2815271,2815289,2815301,2815313,2815331,2815343, with gap word 0010010 (0→12, 1→18). At width 7 the read indices are {0,2,4,6}, giving one upper mark and apex 3. Trial division verifies all sites in this interval. An independent Eratosthenes scan through 20,000,000 found no longer consecutive tape in this band. This scalar span bound works by cutting a **prime residue cycle**; it is a different pentagon from the adjacency graph on five possible half-gap heights in the [cap-ten carry](https://github.com/eliottcassidy2000/math/blob/a46199319097453b6469cd939ae9a0ba72e15fad/research/hadamard-gilbreath-cap-eight-gate-and-cap-ten-pentagon.md), which uses legal transitions between heights.
