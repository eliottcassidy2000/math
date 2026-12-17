# Exact prime run maxima at full gap four and six

The [finite cap-to-admissibility reduction](https://github.com/eliottcassidy2000/math/blob/d5ac2404a39bad95223baffb66ce919d489da525/research/gilbreath-bounded-prime-runs-exact-finite-reduction-to-admissibility.md) gives the framework for arbitrary caps. At the first two nontrivial caps a small fixed wheel does better: both global prime maxima, and their post-small-prime maxima, are attained **unconditionally by actual consecutive primes**.

| Full gap cap | Global maximum, counting primes | Beyond the small wheel primes | Actual witnesses |
| --- | ---: | ---: | --- |
| 4 | 9 | 6 for primes >5 | 2 through 23; 7 through 23 |
| 6 | 24 | 19 for primes >11 | 2 through 89; 13 through 89 |

Every cap-four run past 5 has at most two actual gap-two steps. Every cap-six run past 11 has at most five. These are pointwise ceilings, not asymptotic occurrence or a Gilbreath-wall proof.

## Wheel proof and exact maximal words

Join consecutive units of a period wheel when their gap is at most the cap. Any capped sequence of actual primes past the wheel primes lies in a single component; skipping units cannot cross a forbidden gap or increase the count. Moreover a full gap of two between two retained odd sites must already have been a gap of two in the wheel, so deleting sites cannot create new actual gap-two steps.

For cap four, modulo 30 there is a unique largest component, the translate of (0,4,6,10,12,16) starting at residue 7. All other components are smaller; the largest has two gaps of two. Its actual low witness starts at 7. For cap six, the 480 units of 2310 give largest components of size 19 at starting residues

    13, 221, 961, 1271, 2011, 2221.

There are six distinct offset shapes, three reverse pairs. Their half-gap histograms (counts of 1,2,3) are (5,6,7) for the pair at 13 and 2221, and (5,5,8) for the other four. The maximum of five gap-two steps also occurs in two smaller components of size 16 (starts at 347 and 1901). The six 19-site shapes are all admissible: the replay checks primes up to 19, and their cardinality takes care of all larger primes. Moreover at each indicated start residue the omitted interior sites are already composite by the base wheel for sufficiently large translates; the neighboring wheel components are separated by gaps >6. Thus on those progressions Dickson would give each named shape as an actual maximal run infinitely often. That conditional frequency is not needed for the 19 ceiling or its actual witness.

The early exceptions are all in the initial prime list. Checking primes through 97 gives the entire consecutive run from 2 through 89 at cap six (the next gap is 8), and through 23 at cap four (next gap 6). No later chain can include an early prime without crossing the corresponding barrier.

## Consequence for integer carry and parity resets

On the cap-four odd prime tape a cold segment for the [literal binary-drive reset](https://github.com/eliottcassidy2000/math/blob/109d2729448e789d5cd4a9254d134371571deb13/research/gilbreath-integer-cascade-binary-flush-pascal-ones-budget.md) can contain at most two ones, not an arbitrary number. In particular its four-one **sufficient** bound for flushing two layers at initial height two cannot be certified merely by finding a longer consecutive cold prime run. In the cap-six maximal words the parity matcher sees **12 or 13 odd half-gaps**, but only five are genuine half-gap ones: the other seven or eight come from the hot value three. This is a concrete place where the wheel reset and integer carry bounds are different, even when the maximal wheel template is an actual prime word (13 through 89). It is compatible with the [arbitrary-word wheel resets](https://github.com/eliottcassidy2000/abstract-structures/blob/703d650323ff134dfbd6787f2fac2ee3a2b08c20/research/gilbreath-every-primitive-parity-tape-wheel-reset.md), which are not bounded-length integer-gap assertions.

## Standalone replay

```js
function scan(primes,G){
 const Q=primes.reduce((x,y)=>x*y,1),A=[];
 for(let n=1;n<Q;n++)if(primes.every(p=>n%p))A.push(n);
 const f=i=>A[(i%A.length+A.length)%A.length]+Q*Math.floor(i/A.length);
 const components=[];
 for(let i=0;i<A.length;i++)if(f(i)-f(i-1)>G){
   let j=i+1;while(f(j)-f(j-1)<=G)j++;
   const H=Array.from({length:j-i},(_,k)=>f(i+k)-f(i)),h=[0,0,0,0];
   for(let k=1;k<H.length;k++)h[(H[k]-H[k-1])/2]++;
   components.push([A[i],H,h]);
 }
 return components;
}
const max=(C)=>Math.max(...C.map(([,H])=>H.length));
const A=scan([2,3,5],4),B=scan([2,3,5,7,11],6);
const X=B.filter(([,H])=>H.length===19);
if(max(A)!==6||Math.max(...A.map(x=>x[2][1]))!==2||
   max(B)!==19||Math.max(...B.map(x=>x[2][1]))!==5||
   X.map(z=>z[0]).join()!=[13,221,961,1271,2011,2221].join())throw Error('wheel');
if(X.some(([,H])=>[2,3,5,7,11,13,17,19].some(p=>new Set(H.map(h=>h%p)).size>=p)))
  throw Error('admissibility');
const P=[];for(let n=2;n<=97;n++)if(!P.some(p=>n%p===0))P.push(n);
for(const [g,last,k] of [[4,23,9],[6,89,24]]){
 const j=P.findIndex((p,i)=>i>0&&p-P[i-1]>g);
 if(j!==k||P[j-1]!==last)throw Error('initial prime run');
}
if(P.filter(p=>p>=7&&p<=23).length!==6||P.filter(p=>p>=13&&p<=89).length!==19)
 throw Error('late witness');
console.log(max(A),max(B),X.map(([a,H,h])=>[a,H,h.slice(1)]));
```

## Archive links

- [Self-guarded cap-eight and cap-ten words](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) show why an extremal template needs no invented composite guard. Here the small wheel already supplies the guards explicitly.
- [Gated cap-three second color](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) separates the hot top color from parity. The exact maximal prime tapes put numerical bounds on each top-color count.
- [The shift-thirty targeted cover](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md) constructs new named starts rather than editing old primes. Our extremal progression statement is of the same cautious kind; only the initial actual witnesses are unconditional attainments.
