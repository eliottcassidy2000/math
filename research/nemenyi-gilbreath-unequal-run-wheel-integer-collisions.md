# Equal-span integer seed collisions can pass a finite prime wheel

The [three unequal-run parity construction](https://github.com/eliottcassidy2000/math/blob/6c67b33993377d6fddc16f71a308888827c732e3/research/nemenyi-gilbreath-distinct-run-parity-alias-triangular-minima.md) lifts over raw heights {1,2}, but those lifts fail mod 3. Adding a third height repairs the obstruction. The constructions here are for **synthetic**, wheel-admissible tapes; they do not compete with [actual-prefix minimum-echo obstructions](https://github.com/eliottcassidy2000/math/blob/65a8d0aee4be099bd96d3c99e20a71bed0b3d125/research/shannon-gilbreath-row110-minimum-global-parity-wheel-endpoint-debt.md).

## Center and two excursions

For any finite wheel of odd primes let H be their product and use central half-gap H. Suppose the desired periodic parity mask has even numbers of marked addresses on each of the two raw lanes (even and odd). Give one tape the even marked addresses, the other tape the odd ones. At its own marks each tape alternates H+1,H−1, independently in its physical order; elsewhere use H. Take a common starting location p such that p and p+2 are units at all wheel primes (e.g. p=2H−1). All cumulative locations in each tape are p or p+2 modulo H, since an unmarked step is 2H and the marked deviations alternate +2,−2. Each tape returns to total H times the period length at a phase boundary, so both endpoints agree. All locations remain odd. This works for arbitrarily large **specified finite** wheels but does not imply primality or prime adjacency.

Assigned marks are confined to one lane in each tape, so no two modified heights in that tape are adjacent. Thus adjacent raw differences are 0 or 1 and every row after row zero is binary. After the first fold the integer dynamics are XOR, so any parity alias gives equality of the two entire integer seed rows. For example, repeat the 128-phase support [20,21), [52,55), [85,87), with four even and two odd marks. It vanishes by depth 110 because it is a shift of the six-site alias (its residue coverage mod 32 is even). Four periods using H=15,015 and anchor p=17 were checked directly against {3,5,7,11,13}. The general wheel construction begins at plateau height H, so it does not claim a safe prime-2 wall before the first fold.

## Rooted variants with a common ramp

The large initial height can be avoided for wheels through 5 and 7. From location 3 use the common ramp (1,1,2,3,3,4,5,...,H), of length H+2 when H>=3. From height g=3 after its second occurrence onward the cumulative location is g(g+1)+11. For q=3,5,7 the discriminant −43 is a nonsquare mod q. Thus the ramp passes all these tests (a flagged value equal to q itself is of course allowed before the polynomial part). At H=15 or 105 its last location is 11 mod H, and both 11 and 13 are units for the corresponding tested primes. All successive heights differ by at most one including at the beginning and end of the ramp. The first half-gap is one, so the normalized leading wall stays in {0,1} starting at raw row zero, and the usual external leading 1 is preserved.

* H=15, wheel {3,5}: the common ramp ends before address 20. Use the same distinct widths 1,2,3 listed above. On 512 half-gaps the two tapes share right endpoint 15,101 and exact integer row 110.
* H=105, wheel {3,5,7}: use [108,112) and [124,128); the ramp ends before address 108. The phase polynomial is a shift of (1+X+X²+X³)(1+X^16) and thus a multiple of (1+X)^19. Each lane has four marked sites. On 512 half-gaps both tapes end at 96,191 and have the same integer row 110. This second mask has equal widths four; it is not presented as making the **distinct** widths pass the larger rooted wheel.

The phase is repeated from raw address zero, not appended as a mask after the ramp: its support is zero in the initial ramp, so there is no phase-start error in the overlap of the row-110 cones. All span statements are exact, not just congruences. The wheel is the only arithmetic constraint checked; in particular additional primes can reject these synthetic tapes.

```js
function run(H,m,mask,N,Q,root=true){
 const prefix=root?[1,1,2,...Array(m).fill(3),...Array.from({length:H-3},(_,j)=>j+4)]:[];
 const anchor=root?3:17, out=[];
 for(let r=0;r<2;r++){
  const a=[];let count=0,p=anchor,ones=0;
  for(let i=0;i<N;i++){
   const hit=mask.includes(i%128), hot=hit&&(i&1)===r;
   if(i<prefix.length&&hit&&root)throw Error('overlap '+i);
   const x=i<prefix.length?prefix[i]:H+(hot?(count++&1?-1:1):0);
   if(i&&Math.abs(x-a.at(-1))>1)throw Error('jump');
   a.push(x);p+=2*x;
   if(Q.some(q=>p!==q&&p%q===0))throw Error('wheel '+p);
  }
  if(count&1)throw Error('not balanced');
  let v=a.slice();
  for(let d=0;d<110;d++){if(root&&v[0]>1)throw Error('wall');v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}
  out.push({p,v,h:a[0],prefix:prefix.length,count});
 }
 if(out[0].p!==out[1].p||out[0].v.some((x,i)=>x!==out[1].v[i]))throw Error('neq');
 return {H,N,marks:mask.length,endpoint:out[0].p,d110:out[0].v.length,prefix:out[0].prefix,each:out.map(o=>o.count)};
}
const a=run(15,2,[20,52,53,54,85,86],512,[3,5]);
const b=run(105,2,[108,109,110,111,124,125,126,127],512,[3,5,7]);
const c=run(15015,0,[20,52,53,54,85,86],512,[3,5,7,11,13],false);
if([a.endpoint,b.endpoint,c.endpoint].join()!=="15101,96191,15375377")throw Error("endpoint");
```
