# Five zero contacts on actual consecutive primes with gaps at most eight

Extend the [cap-three computation](https://github.com/eliottcassidy2000/math/blob/d89275140be8120ac0490428695fcbe15b5b2113/research/heraclitus-gilbreath-cap-three-prime-right-edge-first-zero-ceiling.md) by allowing raw gaps 2,4,6,8 and prime starts above 3. A driver bank is read from the right edge of the absolute-difference triangle of the half-gaps, highest row first (the half-gap row is read first). A first-hit bank has positive drivers and jointly optimal total mass N and depth ceil(log2(N+1)). The prescribed q-contact extension appends 2(q−1) unit drivers to such a bank.

**Result.** First-hit launch caps on these prime edges are exactly 1 through 8, improving the cap-six result with raw gap at most six. The repeated-contact maximum lies between **five and six**, improving the four-contact maximum at gap at most six. Five contacts are realized by actual consecutive primes. Six would follow from Dickson; seven is excluded unconditionally.

## Actual witnesses

For N=1,…,8 respectively, here are (first prime, half-gap word, last prime):

    (11, 1, 13)
    (7, 21, 13)
    (5, 12, 11)
    (19, 231, 31)
    (83, 342, 101)
    (67, 213, 79)
    (733, 324, 751)
    (743, 4324, 769)

For five contacts use half-gap word 43212343213. The complete list of primes in the interval is

    391498504343, 391498504351, 391498504357, 391498504361, 391498504363, 391498504367
    391498504373, 391498504381, 391498504387, 391498504391, 391498504393, 391498504399

The driver list is (3,2,1 | 1,1,1,1,1,1,1,1). Launches 1,…,6 each hit zero five times. Found by screening admissible templates modulo small primes and testing each marked prime and unmarked odd integer; independently verified by sieving the **whole** interval with primes through the square root of its last entry. This is a witness, not a minimal-start claim.

## Exhaustion and upper bound

The suffix inequality is d_i≤1+sum of later drivers. Thus the last two drivers are bounded by 1 and 2, and all others by 4. This gives N≤4t−5 at t≥2, while depth optimality requires N≥2^(t−1). These conflict for all t≥5. Enumerate the 340 possible words of lengths 1 through 4. At each later contact prepend two half-gaps; the existing right edge depends only on its right suffix and the two newly exposed drivers must both be 1.

A length-m word is tested by the offsets 0 and twice its partial sums. Require those offsets to omit a residue modulo every prime ≤m+1 (larger primes cannot be covered). For q=1,…,7, exactly **16,20,16,13,8,3,0** words survive. The first column of this sieve allows exactly caps 1–8. The three six-contact survivors, with their optimal first banks, are

    2343212343213   321
    2123432343213   321
    1234321234324   421

For q=7 the necessary modulus test applies to every actual start >17, since the checked block has at most 17 prime entries. For starts 5,7,11,13,17, check the needed blocks directly from the prime sequence: no cap exceeds 4 there and none has more than three contacts. If q>7 were possible, its right suffix for seven contacts would already contradict one of these checks. This exhaustion does not assume a period for the gap word.

A reproducible sieve:
```js
const edge=s=>{
 let a=[...s].map(Number),out="";
 while(a.length){out+=a.at(-1);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 return out;
};
const good=s=>[2,3,5,7,11,13,17].filter(p=>p<=s.length+1).every(p=>{
 let r=0,S=new Set([0]);for(let h of s)S.add(r=(r+2*Number(h))%p);
 return S.size<p;
});
const optimal=b=>{
 let N=0;
 return [...b].map(Number).reverse().every(d=>{
  const ok=d>0&&d<=1+N;N+=d;return ok;
 }) && N>=2**(b.length-1)&&N<2**b.length;
};
let W=[];
for(let t=1;t<=4;t++)for(let v=0;v<4**t;v++){
 let s="";for(let j=0;j<t;j++)s+=1+(v>>(2*j)&3);
 const b=edge(s);if(optimal(b)&&good(s))W.push([b,s]);
}
for(let q=1;q<=7;q++){
 console.log(q,W.length,q===6?W:"");
 W=W.flatMap(([b,s])=>[..."1234"].flatMap(x=>[..."1234"].map(y=>[b,x+y+s])))
     .filter(([b,s])=>edge(s)===b+"11".repeat(q)&&good(s));
}
```

For the conditional sharpness of six, apply the same [CRT isolation principle](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md) as for periodic templates. Use a distinct prime larger than the span to force each unwanted interior position composite. At such a prime none of the marked offsets is killed, and at all unset primes the original admissibility is unchanged. Dickson would realize the marked pattern in a progression after this restriction. The actual witness for five needs no conjecture; neither statement addresses the initial prime-2 wall.
