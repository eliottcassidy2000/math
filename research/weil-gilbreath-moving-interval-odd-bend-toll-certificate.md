# Moving-interval interpolation charges only bends at odd height

The [last-turn tariff](https://github.com/eliottcassidy2000/math/blob/18b23c78d1555b2ebb574eb38c52ec25f754a913/research/gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md) and concurrent [moving-Newton turn bound](https://github.com/eliottcassidy2000/math/blob/da0a0b60b4c7fcd9f177d86325170d13f9e17e5c/research/gilbreath-moving-newton-basis-forces-thousands-of-turns.md) show that a low-loss route cannot simply be assumed straight. The change here is that **bends at even height cost no directions**. Two different straight summation primitives at an odd bend differ by just one shifted binomial, of degree two lower.

Use the normalized consecutive-prime half-gap wall. At a hypothetical first failure of height h and depth d, let s be the last earlier wall 1. In the [terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), choose a larger-parent route from one raw site to the marked row-s height h+1. Count its odd sibling tolls κ and its odd-height internal bends B_odd. Whenever a width-P full-rank pure anchor is available in every alignment modulo 2P strictly before depth d,
```
κ + B_odd >= P/2   (dyadic P≥2).
```
In particular at P=8192, beyond the [134,482,470 receipt](https://github.com/eliottcassidy2000/math/blob/39649bcfa9288ab9876c6e80122f4b1448aae7b2/research/gilbreath-two-selector-8192-physical-collar-mass.md), a route of total loss three requires at least **4,094 bends at odd integer height** before the final toll. This conclusion is uniform in the parity of h. An odd bend here is a direction switch at a marked parent whose own height is odd, not an odd sibling or a count of bends near it.

## Exact interpolation on a nested interval

At age t let L_t be the left endpoint of the marked site's raw dependency interval of length t+1. Going forward, each step appends one new raw endpoint; L_t=L_(t−1) or L_(t−1)−1. Let r_t be the marked height modulo 2, and use generalized binomials as integer-valued functions reduced modulo 2. The entire terminal raw tape, interpreted as its degree-at-most-s Newton polynomial, is
```
f(x) = r_0 + Σ_(t=1..s) r_t F_t(x),
F_t(x) = binom(x−L_(t−1),t).
```
Indeed the new basis term vanishes on the old interval of t sites. Its t-th difference is 1 on every interval (and every lower-degree term has difference zero there), so the coefficient is exactly r_t. This constructs the interpolation by one endpoint at a time, without any invertibility of coordinates on the turned route.

## A bend is a change of primitive

Set G_j^R=binom(x−L_(j−1)−1,j), G_j^L=binom(x−L_(j−1)+1,j), and G_0=1. For t≥2 choose d_t to be the direction of addition t−1; for t=1 use the first direction, which works on either side. Pascal gives F_t=G_t^(d_t)+G_(t−1)^(d_t) (the superscript on G_0 is immaterial). Thus after summing, the constant coefficient contribution is r_0+r_1, a toll. At each internal j the contribution is
```
r_j G_j^(d_j) + r_(j+1) G_j^(d_(j+1)).
```
A parity change contributes one atom and pays one odd sibling. Two zero parities contribute none. Two ones in the same direction cancel. At a turn with two ones, two Pascal applications give the *single* remaining atom
```
G_j^R + G_j^L = binom(x−L_(j−1)−1,j−2).
```
It is charged to the odd-height bend at age j−1. The count is at most κ+B_odd+r_s, before any correction to the last raw endpoint.

## Rank from the actual prime anchor, with no double charge for parity

The terminal-collar polynomial used for the anchor differs from the true raw interpolant only if the final endpoint was toggled. As a polynomial this is ε binom(x−(d−s),s), where ε=h mod 2. The final primitive contributes r_s=(h+1) mod 2, so r_s+ε=1. Hence the corrected polynomial has a sum of at most N=κ+B_odd+1 shifted binomial atoms. Equality on the physical terminal interval determines these integer-valued polynomials globally modulo 2 by Newton interpolation; evaluations in the earlier anchor use this same corrected polynomial, not a different tape.

Sample any shifted binomial on columns u=0,…,P−1 and rows x=C+2Pq+u. Lucas factors it into a high and a low part after splitting at the one possible low-address borrow. Thus its block rank is at most two. If C is congruent to its translation modulo P, this atom has rank at most one. All physical start phases were certified, so align C to one atom (reducing C modulo 2P). The anchor rank is at most 2N−1, and observed rank P gives N≥P/2+1. If several atoms have the same translation modulo P, they are all aligned at once and the same proof subtracts their full number from 2N. No positivity, probabilistic parity assumption, or gap estimate is used in this rank step.

The height-loss use is one way only: κ≤total loss minus the compulsory final unit. The result does not bound how many odd-height bends an actual high route can sustain; that is the next obstruction needed to exclude it.

## Finite replay of the interpolation and cancellation

This checks every marked route and binary tape through eight steps, totaling 174,760 pairs and 1,514,608 point evaluations. The all-prime rank receipt is linked above, not re-sieved here.

```js
function replayBends(max=8){
 const B=(x,j)=>j>=0&&((x&j)===j)?1:0;
 let checked=0,locations=0;
 for(let s=1;s<=max;s++)for(let d=0;d<(1<<s);d++){
   const L=[],turn=[];
   let a=0;for(let i=0;i<s;i++){let x=(d>>i)&1;turn.push(x);a+=x;}
   L.push(a);for(const x of turn)L.push(L.at(-1)-x);
   for(let raw=0;raw<(1<<(s+1));raw++){
     const r=Array.from({length:s+1},(_,t)=>{
       let v=0;for(let j=0;j<=t;j++)if(B(t,j))v^=raw>>(L[t]+j)&1;return v;
     });
     const orient=t=>turn[Math.max(0,t-2)];
     const G=(t,d)=>[L[t-1]+(d?-1:1),t];
     const atoms=[]; if(r[0]^r[1])atoms.push([0,0]);
     if(r[s])atoms.push(G(s,orient(s)));
     let k=r[0]^r[1], bends=0;
     for(let j=1;j<s;j++){
       const I=orient(j),J=orient(j+1);
       if(r[j]!==r[j+1]){k++;atoms.push(G(j,r[j]?I:J));}
       else if(r[j]&&I!==J){bends++;atoms.push([L[j-1]+1,j-2]);}
     }
     if(atoms.length!==k+bends+r[s])throw Error("count");
     for(let x=0;x<=s;x++){
       let v=0;for(const [a,j] of atoms)v^=B(x-a,j);
       if(v!==(raw>>x&1))throw Error([s,d,raw,x,atoms]);locations++;
     }
     checked++;
   }
 }
 return {checked,locations};
}
console.log(replayBends());
```
