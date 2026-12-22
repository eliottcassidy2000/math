# Exact count of maximum OR-feasible affine flats: Fibonacci and its double pole

2026-12-22. Following Riemann's maximum affine dimension theorem for the unsigned prime-switch OR promise. This is the local feasible syndrome language (avoid the substring 010), not actual prime adjacency or a Gilbreath proof.

## Result

Let F_r be the set of affine subspaces of maximum dimension inside the binary length-r language avoiding 010. The maximum dimension is floor(r/2)+1 for r>=1 (with r=1,2 free). Write C_r=|F_r|. Then
* C_(2m)=Fib_m for m>=1 (Fib_1=Fib_2=1).
* C_1=1. For r=2m+3, m>=0, write A_m=C_r. The exact generating function is
```
sum A_m z^m = (7-3 z^2-z^3)/(1-z-z^2)^2.
```
The first values for r=3,5,7,... are 7,14,32,63,123,231,427,776,1394,2479,4373,7661,13343,23122,39892. Thus the odd-length growth is Theta(m phi^m), unlike the even Fib_m law: a single coverage defect produces the double pole.

For disjoint pinned runs the feasible syndrome set is a Cartesian product. Any affine flat projects to a flat in every run; its dimension cannot exceed the sum of their maximum dimensions. Equality forces the flat to equal the product of its projections. Thus its maximum-flat count is exactly the product of the per-run counts. For the 128-slot quadratic pin board, runs have lengths 1 (ten), 3 (four), 7 (one). The number of distinct maximum rank-22 flats is **7^4*32=76,832**. The number is neither support entropy nor a maximum positive cooling certificate count.

## Canonical local check basis

A flat is the solution set of an independent affine dual equation basis. Choose a basis minimizing the sum of its support intervals' lengths. Its left endpoints are distinct, since if two coincide their XOR shortens at least one row; similarly the right endpoints are distinct. Any supported equation lying inside an interval is a combination only of basis rows inside that interval: the unique earliest left and latest right endpoints cannot cancel. Hence for every forbidden triple 010 that the flat avoids, there is at least one detecting basis equation supported in that triple. (If the triple cannot be the restriction of a point, a separating dual equation exists on its three coordinates.)

A singleton fixed to one detects at most the two neighboring centers; fixed to zero detects only its own center. Adjacent pair equality detects the two centers on that pair. Distance-two pair with odd sum or full triple with even sum detects the middle center. No other local equations detect anything. Each basis row covers at most two centers, and there are r-2 centers. Thus codimension >=ceil((r-2)/2), achieved by adjacent pair equalities with one appropriate boundary choice. At optimal codimension every row detects something: capacity 2 per row leaves zero slack for even r and one for odd r.

These min-span bases can be made unique. Because restricted interval subspaces are spanned by the contained basis rows, the list of their intervals is an invariant of the dual space (recover multiplicities by interval inclusion-exclusion). Two rows with the same endpoints in different min-span bases then differ by an equation supported strictly inside their interval. Every row interval has at most three positions, so the only possible ambiguity is a full triple differing from the distance-two pair by a singleton at its middle. Canonically choose the row with no middle coordinate whenever that singleton is present. This does not lose admissibility: if after the replacement a basis row detected zero centers, the entire basis would have insufficient coverage capacity. The resulting local normalized list is unique. Conversely any independent list with distinct endpoints and this normalization which covers all centers defines an admissible affine flat. Independence and consistency follow from distinct left endpoints.

For even r=2m, exact capacity forces every row to detect two distinct centers and the row cover sets partition the middle 2m-2 centers. Each size-two cover is either adjacent centers (adjacent equality row) or centers at distance two (the midpoint is pinned to 1). These correspond bijectively to perfect matchings of the square of the path on 2m-2 center vertices. At the left end one either pairs the first two, or necessarily pairs 1 with 3 and 2 with 4. The two choices consume one or two pairs, yielding Fibonacci Fib_m.

## Exact odd-run transfer and recurrence proof

For odd r, the total unused center coverage capacity is exactly one. Process possible equation starts i=1,...,r. In a normalized list choose one of the following six moves (including no equation):
```
kind                        span delta   centers rel. i-1  full triple
none                             -1           000              no
singleton zero                    0           010              no
singleton one                     0           101              no
adjacent equality                 1           110              no
distance-two odd parity           2           100              no
full triple even parity           2           100              yes
```
Here center sets are bit masks with bit0 referring to i−1, etc.; bits outside the r−2 interior centers are discarded. Track:
* two bits of future reserved right endpoints, so right endpoints never duplicate;
* two bits of pending center coverage;
* one bit indicating a full triple started one step previously (prohibits its midpoint singleton by canonicalization);
* one bit of spent capacity slack.

A nonempty row spends 2 minus the number of newly covered allowed centers. This quantity is nonnegative; reject slack>1. When advancing past the last possible row covering center i−1, require that center already covered. There are exactly 64 state addresses, including unreachable ones. End slack=1 for odd r,0 for even. This counts each normalized dual basis once, hence every maximum affine flat once.

Fix start two boundary moves, let T be the unrestricted interior move, and finish with the two right-boundary moves. For odd r>=5 the interior lengths are 1,3,5,..., so the two-step operator is B=T². The code below gives a finite exact Cayley–Hamilton certificate for the claimed 4th-order recurrence: on the start vector u after one interior move, form
```
v=(B^4−2B^3−B^2+2B+I)u.
```
Apply the final functional to B^k v for k=0,...,63. All 64 evaluations vanish exactly. Since B has dimension64, Cayley–Hamilton then implies vanishing for every k, not just the sample horizon. The boundary r=3 has exactly seven affine hyperplanes excluding 010; the recurrence including that boundary is checked at its first applicable index. The first four terms are 7,14,32,63, giving the stated numerator and double Fibonacci denominator (1-z-z²)^2. Mod2 the recurrence reduces to A_(m+4)=A_(m+2)+A_m, so the exact parity clock has period six, 100111.

## Replay

```js
const pc=x=>{let s=0;while(x){x&=x-1;s++}return s};
const choices=[[-1,0,0],[0,2,0],[0,5,0],[1,6,0],[2,4,0],[2,4,1]];
const enc=(R,C,T,s)=>R+4*C+16*T+32*s;
function trans(u,allowed,lmax,require){
 let v=Array(64).fill(0n);
 for(let j=0;j<64;j++)if(u[j]){
  let R=j&3,C=(j>>2)&3,T=(j>>4)&1,s=j>>5;
  for(let [l,c,t] of choices){
   if(l>=0&&(l>lmax||(R>>l&1)||(T&&l===0)))continue;
   let h=c&allowed;if(l>=0&&!h)continue;
   let z=s+(l<0?0:2-pc(h&~C));if(z>1)continue;
   let cc=C|h;if(require&&!(cc&1))continue;
   let rr=R|(l>=0?1<<l:0);v[enc(rr>>1,cc>>1,t,z)]+=u[j];
  }
 }return v
}
const e=Array(64).fill(0n);e[0]=1n;
const start=trans(trans(e,4,2,false),6,2,false);
const mid=u=>trans(u,7,2,true),B=u=>mid(mid(u));
function finish(u,s){let v=trans(trans(u,3,1,true),1,0,true);return v.slice(32*s,32*(s+1)).reduce((a,b)=>a+b,0n)}
let U=[mid(start)];for(let i=1;i<=4;i++)U.push(B(U.at(-1)));
let V=U[4].map((x,i)=>x-2n*U[3][i]-U[2][i]+2n*U[1][i]+U[0][i]);
let checks=0;for(let i=0;i<64;i++){if(finish(V,1)!==0n)throw Error("recurrence");checks++;V=B(V)}
let odd=[7n];let w=mid(start);for(let m=0;m<30;m++){odd.push(finish(w,1));w=B(w)}
for(let i=4;i<odd.length;i++)if(odd[i]!==2n*odd[i-1]+odd[i-2]-2n*odd[i-3]-odd[i-4])throw Error("odd");
let even=[1n],v=start;for(let m=0;m<30;m++){even.push(finish(v,0));v=B(v)}
for(let i=2;i<even.length;i++)if(even[i]!==even[i-1]+even[i-2])throw Error("even");
console.log({checks,odd:odd.slice(0,16).map(String),even:even.slice(0,10).map(String),full128:String(odd[0]**4n*odd[2])});
```

An independent exact-cover enumeration of candidate local rows and RREF deduplication matched the transfer for every r through 27. Unlike this finite crosscheck, the state-space identity proves the all-r recurrence.

## Three old mechanisms

* [July Fibonacci boxes / K4 matchings](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): the two disjoint crossing edges on four consecutive centers are the third K4 matching, versus the adjacent pair matching. On the path-square only those two survive, explaining the Fibonacci two-block recurrence rather than all K4 matchings.
* [March Delannoy marked diagonal steps](https://github.com/eliottcassidy2000/math/commit/b7167e2996d1bac2764555795a6bbd1db3571a83): counting one localized exceptional move across a product of two ordinary transfer regions is the formal origin of a doubled generating-function pole. Here the single coverage slack has that effect rigorously, and is not inferred from a sequence match.
* [March Frobenius/Walsh/Baer Fibonacci polynomial](https://github.com/eliottcassidy2000/math/commit/9576079077ca30dc50b54e073c29dd1f08ea81a6): the characteristic factor x²−x−1 becomes the order-three polynomial x²+x+1 modulo2. Here its square yields a six-phase parity clock on the odd-run flat count, a literal doubling of the old factor rather than just the recurrence's numerical similarity.

The remaining prime-specific task is to find which of these full affine flats can contain the marked signed residue and height constraints of real cooling tapes, or to bound the number that survive those extra cuts.
