# At sharp four-gram width, every fixed modulus can miss the first failure

The [sharp wheel-admissible four-gram width is thirteen](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). At that same width there is no universal fixed modulus (nor any preselected finite set of moduli) that repairs the loss of order by reading the residues of *all* thirteen half-gaps. This strengthens a collision of one mod-5 bit to a collision of the entire modular tape.

For an integer (y>16) put
```
A(y) = 1 2 4 8 | 16 2 4 8 | y 2 4 8 | 3
B(y) = 1 2 4 8 | y 2 4 8 | 16 2 4 8 | 3
```
Both have the same four-letter ends and four-gram inventory: the two middle blocks are closed walks based at the three-letter state ((2,4,8)). Swapping them changes no directed edge counts. Their only different coordinates are gaps 5 and 9 (numbered from one). For A the first seven leading entries of the absolute-difference triangle are ((1,1,1,1,1,1,3)), computed from the fixed first seven letters. For B the depth-four entry is (y-15), by differencing the prefix ((1,2,4,8,y)) for (y>16), and all earlier entries are 1. Thus the first-failure depths, with depth zero the input, are **six and four**.

For any proposed modulus (Mge 1), choose (y=16+operatorname{lcm}(M,510510)t) for a positive integer (t), where (510510=17#). The two tapes are identical coordinatewise modulo (M), so their physical offset lists also coincide coordinatewise modulo (M). This works even if the gap readings are adaptive: every input to the reader is the same, though a modulus chosen after inspecting the exact four-gram record is a different question.

**Shared all-prime wheel.** The union of the two offset sets has at most 18 sites: the first five and last five sites of the tapes agree. For primes no larger than 17 both offset sets reduce to the same residues as the folded (y=16) tape. Its offsets are
```
0 2 6 14 30 62 66 74 90 122 126 134 150 156
```
respectively missing (1,1,3,5,4,3,1) modulo (2,3,5,7,11,13,17). Every larger prime has more than 18 residues. The pair is therefore jointly admissible, not merely separately admissible. A small explicit example for (M=5) is (y=91) (span 306), not requiring the sufficient large CRT step. Its union misses (1,1,3,1,5,5,1) at those same primes.

These are wheel certificates, not unconditional consecutive-prime realizations. For each fixed (y) the [fixed-separation plus CRT guards argument](https://github.com/eliottcassidy2000/math/blob/a40ac1e0966a995fd3cb74fc13b18bfb8546f77a/research/gilbreath-trigram-common-wheel-sharp-width-ten.md) gives actual consecutive windows only **conditional on Dickson**: take a separation beyond the span divisible by the primes through 28, then reserve each interior unwanted site using a distinct guard prime larger than the combined diameter. This result neither bounds actual prime runs nor proves anything about the prime-2 wall.

## Replay

```js
const T=y=>[[1,2,4,8,16,2,4,8,y,2,4,8,3],
            [1,2,4,8,y,2,4,8,16,2,4,8,3]];
const off=v=>{let s=0;return [0,...v.map(x=>s+=2*x)]};
const sig=v=>JSON.stringify([v.slice(0,4),v.slice(-4),
  v.slice(3).map((_,i)=>v.slice(i,i+4).join(",")).sort()]);
function first(v){let j=0;while(v.length&&v[0]===1){
  j++;v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
}return j;}
const ps=[2,3,5,7,11,13,17];
for(const [m,y] of [[5,91],[1,16+510510],[60,16+4*510510]]){
 const [A,B]=T(y),u=new Set([...off(A),...off(B)]);
 if(sig(A)!==sig(B)||A.some((x,i)=>(x-B[i])%m)||
    first(A)!==6||first(B)!==4||u.size>18||
    ps.some(p=>new Set([...u].map(x=>x%p)).size===p))throw Error("collision");
}
```
