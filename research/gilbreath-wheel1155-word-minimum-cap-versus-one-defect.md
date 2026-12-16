# The first new wheel-11 word is much harder to repair with one defect

Take the [first new wheel-11 word](https://github.com/eliottcassidy2000/math/blob/e40e48b6b9fdbb585ee9f7aacf6d4462ee4020fb/research/gilbreath-unit-half-gap-wheel-7-11-new-exclusions.md), `121121211221122112121122121`. Extend [the 19-letter repair test](https://github.com/eliottcassidy2000/math/blob/eb04d594ee58fa3f5cc9e231ec5d88fab9376dc7/research/gilbreath-first-wheel105-word-all-prime-one-defect-repair.md): half-gaps are positive integers, every consecutive absolute half-gap difference is c mod 3 for c=1 or 2, and a defect is a difference larger than c. Require the cumulative doubled gaps to omit a residue modulo every prime. The starting residue mod 3 is prescribed by the word; other prime phases may be chosen by CRT.

| absolute-difference residue c | least cap | least defects at that cap | least cap with one defect | size of the one defect at that cap in a witness |
|---|---:|---:|---:|---:|
| 1 | 8 | 5 | 47 | 7 |
| 2 | 11 | 5 | 38 | 17 |

At the small caps a witness is unique in the displayed orientation among sequences with at most five defects. At the least one-defect caps there are respectively two and three witnesses. Unlike the 19-letter example, choosing only one repair is substantially more expensive than minimizing the largest gap; for these caps the residue-2 branch even beats residue 1 in the one-defect problem while losing in the unrestricted one.

Small-cap witnesses:
```
1: 8,7,6,5,4,8,7,6,2,3,4,3,2,3,4,3,2,1,8,7,3,2,3,7,8,7
2: 2,4,6,8,10,5,7,9,11,9,4,6,8,6,1,3,5,10,5,7,9,11,9,7,5,7
```
One-defect witnesses:
```
1: 47,46,45,44,43,44,43,42,41,42,43,42,41,42,43,36,35,34,35,34,33,32,33,34,35,34
2: 5,7,9,11,13,11,13,15,17,15,13,30,32,30,28,30,32,34,32,34,36,38,36,34,32,34
```
For the listed small-cap witnesses, the occupied residue counts at primes (2,3,5,7,11,13,17,19,23) are respectively (1,2,4,6,10,12,16,14,17) and (1,2,4,6,10,12,15,16,17). For the listed one-defect witnesses they are (1,2,4,6,9,12,11,14,13) and (1,2,4,6,10,12,14,16,15). Primes above 27 cannot be filled. Offsets are admissible, not an unconditional consecutive-prime run.

## Exact replay

Keep the last actual gap, cumulative offset, and seven occupied-residue masks. A fully occupied prime mask permanently rules out the branch. Each next gap is filtered by the actual next mod-3 letter. For the one-defect check one can equivalently loop over the defect location and its magnitude c+3j; all signs are forced by the three adjacent letters and the chosen magnitude.
```javascript
const w="121121211221122112121122121", P=[5,7,11,13,17,19,23], mod=(x,p)=>(x%p+p)%p;
function solve(c,B,lim) {
  const A=new Uint32Array(P.length).fill(1), book=Array.from({length:26},()=>new Uint32Array(P.length));
  const F=P.map(p=>(1<<p)-1);let n=0;
  function visit(i,g,x,d) {
    book[i].set(A);
    for(let j=0;j<P.length;j++)if((A[j]|=1<<(x%P[j]))===F[j]){A.set(book[i]);return;}
    if(i===25)n++;
    else for(let h=1;h<=B;h++){
      const e=Math.abs(h-g);
      if(e%3!==c || d+(e>c)>lim || mod(+w[0]+x+2*h,3)!==+w[i+2])continue;
      visit(i+1,h,x+2*h,d+(e>c));
    }
    A.set(book[i]);
  }
  for(let f=1;f<=B;f++)if(mod(+w[0]+2*f,3)===+w[1])visit(0,f,2*f,0);
  return n;
}
for (const [c,b,h,k] of [[1,8,47,2],[2,11,38,3]]) {
  if(solve(c,b-1,25)||solve(c,b,4)||solve(c,b,5)!==1||
     solve(c,h-1,1)||solve(c,h,1)!==k) throw Error([c,b,h,k]);
}
```
