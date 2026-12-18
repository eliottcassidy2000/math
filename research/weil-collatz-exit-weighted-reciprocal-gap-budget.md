# Collatz: charge the height of exits as well as the width of gap chains

For the 447 candidate periods in [Banthia's list](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), a primitive positive cycle, if one exists, must contain at least **42,182,317,616,031 odd sites at or above twice its minimum**. This strengthens the [marked-halving width bound](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md) by 10,187,447,687 at the minimum over the list. This excludes shapes, not periods in isolation.

## Two charges from the same exit mark

Write m>1 for the least odd site, k for the odd period, h for the total halvings, and D=h log(2)-k log(3)>0. Let s count sites outside [m,2m) and e count in-band sites whose successor exits. Set n=k-s-1 and p=3e+1. For p<=n, define F(n,p) by balancing n gaps among p paths: if n=pq+r with 0<=r<p, put C(q)=2(3^q-2^q) and F=p C(q)+r[C(q+1)-C(q)]. The marked-halving proof gives F(n,p)<m: it retains the primitive integer gap vector, and splitting paths only lowers their width load. The exit capacities e<=s and p<=n/2 hold in the range tested below.

An exit from the minimum band cannot go below m and must use exactly one halving: two or more halvings could never reach 2m from x<2m. Hence every exit source satisfies x >= (4m-1)/3. Relative to the crude reciprocal ceiling 1/(3m), an outside site costs at least one half of that ceiling; an in-band exit source costs a fraction at least (m-1)/(4m-1) >= 1/5, since m>=5 (3 cannot be a cycle site, as the odd map has no image divisible by 3). The two sets are disjoint. The exact cycle product and log(1+t)<t give

    3 D F(n,3e+1) < k - s/2 - e/5.

Thus giving a candidate an extra exit pays for more gap chains, but also reduces the allowable height. No independence assumption enters.

## Eliminate the unknown e without dropping its charge

Interpolate F for real n,p by the same formula with q=floor(n/p). In each sector, write L=C(q+1)-C(q), so F=nL-p(qL-C(q)), continuously across sector walls. Here C(q)<L/2 and F<=nL. For p<=n/2 the logarithmic p derivative is at most -1/(2n); the logarithmic n derivative is at least 1/n. Put B=k-s/2-e/5>n. At fixed s, log(F/B) has derivative in e at most -3/(2n)+1/(5B)<0. The weakest necessary test therefore occurs at e=s, not at e=0, retaining both charges. Along e=s the log derivative in s is at most -1/n-3/(2n)+7/(10B)<0. We may binary search the first pass in 0<=s<=floor((k-3)/7), which ensures 3s+1<=n/2. If the actual s lies beyond that range it already exceeds any found threshold.

## Exact replay (JavaScript)

Fetch the linked CSV; assign its contents to csv. The integer bounds on logarithms are inherited from the shared-width replay. Its tail follows from a geometric majorant on the positive atanh series. The cutoff guard below makes large q an immediate failure even in the unweighted test.

```js
const S=10n**65n;
function logInterval(d) {
  let lo=0n;
  for(let j=0n;j<70n;j++) lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
  const den=141n*d**139n*(d*d-1n);
  return [lo,lo+70n+(2n*S+den-1n)/den];
}
const [lo2]=logInterval(3n),[,hi3]=logInterval(2n);
let rows=0,best=null;
for(const line of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=line.split(",").map(BigInt), D=h*lo2-k*hi3;
  if(D<=0n || 3n**199n*3n*D<k*S) throw Error("cutoff");
  const ok=s=>{
    const n=k-s-1n,p=3n*s+1n,q=n/p,r=n%p;
    if(q>200n)return false;
    const F=2n*p*(3n**q-2n**q)+2n*r*(2n*3n**q-2n**q);
    return 30n*D*F < (10n*k-7n*s)*S;
  };
  let l=0n,u=(k-3n)/7n;
  if(!ok(u))throw Error("search range");
  while(l<u){const s=(l+u)>>1n;if(ok(s))u=s;else l=s+1n;}
  if(!best || l<best[1]) best=[N,l];
  rows++;
}
if(rows!==447 || best[0]!==11115567857750527n || best[1]!==42182317616031n)
  throw Error("unexpected result");
```

First four thresholds: 42182317616031, 46420268451867, 50712963525320, 54176691713475, in CSV row order. Logarithm rounding is outward: replacing D by its lower endpoint only weakens rejection.

## Three archive mechanisms used

- [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md): retain the real carry. A modular wrap does not imply x>=(4m-1)/3; an actual exit does.
- [Height versus precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md): charge integral ternary width against an independently bounded real height. The exit mark now lowers the analytic ceiling and changes the combinatorial floor in opposite directions.
- [Moore/Petersen versus branching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/moore-cycle-vs-branching/archive-notes.md): count lost adjacencies rather than adding formal successors; the existing 3e+1 factor is an incidence budget, separate from branching degree. A next test is to separate outside re-entry marks by exponent, because a>=3 implies x>=(8m-1)/3 and a larger reciprocal debit.
