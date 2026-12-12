# One or two odd taps repair a punctured Pascal cube

December 12, 2026. In the binary guarded Gilbreath spike model, a family of 2^r even taps can force either one or two odd taps in its cheapest completion. The exact decision and the number of minimum completions depend on **where a gap lies below the first required bit**, not just on the rank of the parity constraints. This extends the [exact fixed-rail parity interface](https://github.com/eliottcassidy2000/math/blob/247e0ac8270f0cc50418e970954c359eac8019d2/05-knowledge/results/cauchy_gilbreath_pascal_single_even_all_heights_20261212.md) and the [two-even least-bit rule](ramanujan_gilbreath_three_tap_least_bit_rails_20261212.md).

## Fixed rail and carry positions

The full width is 2M, M=2^D. Use D-bit masks. Choose a nonzero required mask c and a disjoint forbidden mask J. Take the stripped even tap support
```text
B = {c OR I : I is a submask of J}.
```
The inverse Pascal parity on even sites is E(u)=[c⊆u and u∩J=∅], since the sum of (−1)-free Boolean monomials over all I is the product of the factors (1+u_j) over J in F₂. Let O(u) be the stripped odd-tap parity; the odd sites actually read E(u)+O(u). The guard is O=1 on E and O=0 on the positions immediately before an entrance into E.

Put q=least set bit of c, j₀=least set bit of J (j₀=+∞ if empty), and w=popcount(c). An entrance is v with E(v)=1 and E(v−1)=0. Its least set bit t is either q, or is an index with j₀<t<q and t outside J. Indeed t≤q because v contains c. The predecessor loses bit t and turns on every lower bit. If t=q it loses a required bit; if t<q it enters exactly when that lower turn-on hits a forbidden bit. Every listed t is realized.

There are L=2^(D−w−|J|) positions with E=1, and R=L/2^min(q,j₀) entrances. To see the second formula, the test on v is simply that all bits below min(q,j₀) are zero, together with E(v)=1: if j₀<q the bit j₀ is already forbidden, and if q≤j₀ the first possible entrance is at q. All the lower tested bits are free under E. Because the inverse Pascal read on the odd rail is triangular, these L+R specified values give rank L+R.

## Exact minimum odd support

* If **no** t with j₀<t<q lies outside J, one odd tap suffices. Its stripped address must be a submask of c and contain bit q. There are 2^(w−1) choices, all minimum. Indeed the tap must be visible on E, so it avoids J and its restriction to E is constantly 1 precisely when it is a submask of c. It becomes zero at every entrance predecessor exactly when it uses bit q.

* Otherwise let t₀ be the **first** index above j₀ outside J (so t₀<q). Exactly two odd taps are needed, and the number of minimum repairs is
```text
2^(2w−1) · (2^t₀ − 2^j₀).
```
  A single tap was necessarily a submask of c and would remain 1 immediately before every entrance of carry t₀. With two taps, exactly one is visible on E: any visible tap evaluates to 1 at the maximal site of E. Call the visible address a (necessarily a⊆c) and the other b (necessarily b intersects J). Before each entrance of carry t<q the visible tap is 1. The intersection of all corresponding predecessor masks is c together with the bits strictly below t₀. So b must be contained there. Before a carry-q entrance, its inclusion is false exactly when b uses bit q. Thus b must use bit q iff a does. These same conditions suffice at every required position. Choose the common status of q, the other bits from c independently on both taps, and a low part for b meeting J. The forbidden bits below t₀ form the interval j₀,…,t₀−1, leaving 2^j₀ low choices that do not meet J. This gives the stated count.

A boundary witness: with D=4 and c=4, take J=3 or J=9. Both even rails have four taps, two forced sites, two entrances, and the **same seam rank four**. But J=3 has minimum odd weight one, while J=9 requires two. In the latter case the two minimum odd supports are {0,1} and {4,5} in stripped coordinates. Thus even the rank-minimal unweighted interface does not determine the minimum Pascal support weight.

## All weights when the punctures are high

If every bit of J lies strictly above q, none of those bits turns on at an entrance predecessor. Every odd tap meeting J is therefore completely free, in number M−M/2^|J|. Delete the J coordinates from the other taps and sites; it preserves both required cubes, including their carry bit q. The constrained part is exactly Cauchy's one-even-tap problem with compressed required address c'. Its full weight polynomial is the published single-even polynomial for (D−|J|,c') multiplied by
```text
(1+z)^(M−M/2^|J|).
```
For low punctures this factorization need not hold. In fact the odd taps meeting J alone have full rank R on the entrance equations when j₀<q: every entrance predecessor u meets J, and the columns indexed by those u form a triangular matrix with unit diagonal on the same named rows. They affect none of the E equations. This is why low punctures can supply a repair which high punctures cannot even see.

## Replay

Node.js checks 301 fixed rails and 120,985 direct odd-support tests. All statements concern the finite guarded model, not the actual prime-gap rows.
```js

const sub=(a,b)=>(a&b)===a,pc=a=>{let n=0;for(;a;a&=a-1)n++;return n;};
let cases=0,obs=0;
for(let D=1;D<=5;D++){const M=1<<D;
 for(let c=1;c<M;c++)for(let J=0;J<M;J++)if(!(c&J)){
  const q=31-Math.clz32(c&-c),j0=J?31-Math.clz32(J&-J):D;
  let t=j0+1;while(t<q&&(J>>t&1))t++;
  const fail=t<q, w=pc(c), ec=1<<(D-w-pc(J));let m=0,r=0,one=0,two=0;
  const E=Array.from({length:M},(_,u)=>+(sub(c,u)&&!(J&u)));
  const enter=E.map((x,u)=>+(u+1<M&&!x&&E[u+1]));
  for(let u=0;u<M;u++){m+=E[u];r+=enter[u];}
  if(m!==ec||r!==ec/2**Math.min(q,j0))throw Error("rank");
  function passes(s){obs++;return E.every((v,u)=>!(v||enter[u])||v===s.reduce((p,a)=>p^+sub(a,u),0));}
  for(let a=0;a<M;a++)if(passes([a]))one++;
  for(let a=0;a<M;a++)for(let b=a+1;b<M;b++)if(passes([a,b]))two++;
  if(one!==(fail?0:2**(w-1))||(fail&&two!==2**(2*w-1)*(2**t-2**j0)))throw Error([D,c,J,one,two]);
  cases++;
 }
}
console.log(cases,obs);
```
