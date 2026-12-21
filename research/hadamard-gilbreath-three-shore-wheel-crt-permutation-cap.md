# Three-shore active wheel: the 84-to-64 cutoff

This extends [Euclid's two-active-prime wheel obstruction](https://github.com/eliottcassidy2000/math/blob/eb5dc1e8c63c5d93b7c940c9c72daf8f013ed32a/research/euclid-gilbreath-two-active-primes-cross-wheel-cutoff.md). Consider consecutive sites with increasing half-offsets s i+a_i, a_i∈{0,1,2}, integer slope s≥3. A corresponding prime tape has p_i=P+2(s i+a_i), with all primes above the wheel primes.

For r distinct labels and r active odd primes p_i (none dividing the slope, labels distinct modulo each p_i), a site cannot be filled exactly when its r primes forbid all r labels. Each permutation of labels gives one CRT class; these r! classes are distinct. They form a translate of the inverse-slope dilation of the CRT permutation set (include a global minus sign with the plus convention for offsets). A translate changes the preferred phase but not the largest safe cyclic gap. This makes the largest adjacent gap minus one the exact unrestricted wheel width. It generalizes the two conflicting bit addresses to a permutation of the shores.

For labels 0,1,2 and primes 3,5,7 the undilated permutation residues are {7,50,51,56,57,100} modulo 105. The largest unrestricted width is **84**, attained only at slopes ±37 modulo 105. With a nonzero literal binary third row, the largest width is instead **64**, at slopes ±34 modulo 105. Thus a graph of local three-symbol states rules out a longer affine prime tape unless at least one of 3,5,7 divides its slope. This obstruction does not use the number of defects and does not constrain the prime-2 wall.

At slope 34 modulo 105, one longest tape starts at wheel index 92. Its 64 labels and literal third row are

    0102212212110100102212110102200102200110110100102200110100100112
    1111101010101011111010101100111100100110101011100100101011000

## Exact finite recurrence

The following replay tracks precisely the last three labels and whether a binary 1 has appeared. Increasing raw offsets make the first difference signed with a fixed sign; the affine slope then cancels in the second difference. On appending d to a,b,c the third entry is abs(abs(d−2c+b)−abs(c−2b+a)). Reject if it exceeds one. No predecessor information beyond the state is needed.

```js
const M=105,P=[3,5,7],abs=Math.abs,gcd=(a,b)=>b?gcd(b,a%b):a;
let bestRaw=0,bestBin=0,rawSlopes=[],binSlopes=[];
for(let s=1;s<M;s++)if(gcd(s,M)===1){
 const A=Array.from({length:M},(_,i)=>[0,1,2].filter(a=>P.every(p=>(s*i+a)%p)));
 let rr=0,bb=0;
 for(let st=0;st<M;st++){
  let n=0;while(n<M&&A[(st+n)%M].length)n++;rr=Math.max(rr,n);
  let states=new Set([0]);
  for(let i=0;i<n;i++){
   let E=new Set;
   for(let k of states)for(let d of A[(st+i)%M]){
    let r=k%27,c=r%3,b=(r/3|0)%3,a=r/9|0;
    let z=i<3?0:abs(abs(d-2*c+b)-abs(c-2*b+a));
    if(z<=1)E.add(3*(r%9)+d+27*Number(k>=27||z===1));
   }
   if(!E.size)break;states=E;
   if([...states].some(k=>k>=27))bb=Math.max(bb,i+1);
  }
 }
 if(rr>bestRaw){bestRaw=rr;rawSlopes=[];}if(rr===bestRaw)rawSlopes.push(s);
 if(bb>bestBin){bestBin=bb;binSlopes=[];}if(bb===bestBin)binSlopes.push(s);
}
if(bestRaw!==84||bestBin!==64||String(rawSlopes)!=='37,68'||String(binSlopes)!=='34,71')throw Error('cutoff mismatch');
```

## Conditional sharpness on consecutive primes

Choose a positive slope congruent to 34 mod 105 and divisible by all primes 11 through 61. The 64 selected offsets are admissible: the displayed phase avoids 3,5,7; other primes up to 64 see at most three residues; larger primes cannot be exhausted by 64 sites; and the start may be chosen odd. Give each unselected odd position in the finite offset span its own distinct guard prime larger than the whole span, and fix the start to make that position composite. Those guards cannot strike a selected position; the selected affine linear forms in the remaining free progression are admissible. Dickson would thus realize the 64-site extremum on consecutive primes. No unconditional witness at 64 is asserted.
