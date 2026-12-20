# Exact phase modulus for a one-variable Gilbreath cone

[Heraclitus's screened-cone theorem](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md) shows why the universal phase modulus must contain the binomial coefficients. Even with **just one unknown top site**, binomial coefficients undercount the modulus: the exact minimum at depths 1 through 6 is **1, 2, 3, 12, 120, 720720**. At depth six the binomial row alone gives 60.

Fix a depth d. Let every top site but one be a singleton and the remaining site a progression of step M, and optionally screen any intermediate cells by step-M progression boxes. Require the support to be representable as a union of boundedly many step-M L progressions, with the bound depending only on d. The minimum integer L is the lcm of every nonzero absolute coefficient of every strict signed stencil at depth d.

* Sufficiency: along the one-dimensional interval, each new absolute-value gate can only split an existing affine piece at its one zero. Thus the number of affine pieces depends only on d. On each piece the screen clips an interval of variable indices, or rejects it entirely on residue grounds (residues are constant mod M). The apex support is a singleton or a step-M|c| progression. If |c| divides L this splits into at most L/|c| step-M L progressions.
* Necessity: **every assignment of strict comparison signs occurs.** Starting at a positive apex, reconstruct each higher row from a sufficiently large first value and successive signed increments given by the lower row. All values can be made positive. The integer construction is strictly inside the sign region. Scale it by an arbitrarily large factor to permit an arbitrarily long one-site variation at step M with no sign change. The resulting support has step M|c|. If |c| does not divide L, no step-M L progression contained in it has two points, so a bounded representation is impossible.

For the finite census propagate apex coefficient vector (1) upward. Independently negate each entry or leave it alone, then send its negative to the left parent and its positive to the right parent. Deduplicate the full vectors after each layer (not just marginal coefficient sets). This enumerates exactly the signed stencils. At depth six, for site j=2 every odd coefficient magnitude through 15 occurs and for j=3 every even magnitude through 20 occurs, including 0. The additional phases are not numerical artifacts: even 7, 11 and 13 are compulsory although they divide no binomial coefficient in that row.

The same recurrence has a direct signed-path interpretation. At j=1 each of the d source-to-apex paths switches lanes exactly once. The ratio between consecutive path signs can be prescribed independently by selecting the relative gate signs in the corresponding row. Hence every magnitude with the parity of d up to d occurs there, with no enumeration. More generally, parity and the binomial magnitude bound follow from the path count; whether they suffice for every j,d is a separate question.

```js
let states=[[1]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d=1;d<=6;d++){
  const next=new Map(), mags=Array.from({length:d+1},()=>new Set());
  for(const a of states)for(let mask=0;mask<(1<<d);mask++){
    const b=Array(d+1).fill(0);
    for(let i=0;i<d;i++){const z=(mask>>i&1)?a[i]:-a[i];b[i]-=z;b[i+1]+=z;}
    b.forEach((z,i)=>mags[i].add(Math.abs(z)));
    if(d<6)next.set(b.join(),b);
  }
  const m=mags.flatMap(s=>[...s]).filter(Boolean);
  console.log(d,m.reduce((l,c)=>l/gcd(l,c)*c,1));
  states=[...next.values()];
}
```

This is a worst-case phase lower bound for arbitrary positive tapes, not a prime adjacency theorem or a lower bound for an adaptive representation allowed to choose its own modulus.
