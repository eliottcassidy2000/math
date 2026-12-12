# An exact linear-width quartic edit band after the second-star threshold

This extends the [second-star parity boundary](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7) and the [first post-boundary value](https://github.com/eliottcassidy2000/math/commit/bceffa4386c40e2ed272e7efffa70bc2a1c45ace). Let h=floor((n−1)/2), h≥400, s=2h+u and 1≤u≤floor(h/20), where s is the minimum support size modulo vertex switching and global reversal. Put B=s(n−3)(n−s−1). Then
```
min w₄ = B + 2(n−1)(h+u)(h−2) +
    { 2(n−1)u(h−2)+4(h+u)       if n=2h+2,
      2(n−1)(u+1)(h−3)          if n=2h+1. }
```
In even order the minimizing support is two disjoint h-stars and an extra u-edge star (or triangle when u=3) inside either leaf set. In odd order the minimizing support is one h-star and an (h−1)-star capped by u+1 pairwise-intersecting edges within its leaves. The entire capped support lies inside the first star's leaf set or wholly outside it.

## Force the first saturated hub

As in [Hadamard's fractional charge](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a), a g-edge graph of maximum degree E has U≥g((g+1−E)/2−√(g/2)) disjoint edge pairs. A marked E-edge star alone gives U≥(g−E)(E−2). The [actual-hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) decomposes the normalized increment (w₄−B)/(2(n−1)) into the hub term, at least (1−2/h)U_H from its residual H, and other nonnegative terms. We may compare against the larger odd target throughout this saturation step: the normalized odd correction exceeds the even one by h−3−u−4(h+u)/(2(n−1))>0.

In a minimal representative all degrees are ≤h. If D=max degree≤2h/3, the fractional charge directly on s edges gives U≥4h²/3−(12/5)h^(3/2)≥(4/3−3/25)h². Its weighted contribution (1−2/h)U already exceeds the combined normalized target (h+u)(h−2)+(u+1)(h−3)≤1.1h²+h.

So write D=h−x with 0≤x<h/3. If x>0 the first hub's loss relative to (h+u)(h−2) is x(u+x+2). The residual has r=h+u+x edges. With E=max degree in H≤h/2 the fractional charge yields U_H≥h²/5: r≥h and √(r/2)≤h/20 in the stated range. This suffices since
```
x(u+x+2)+(u+1)(h−3) ≤ (8/45)h²+(5/3)h.
```
With E≥h/2 use the concave bound (r−E)(E−2), checking endpoints h/2 and D. At low endpoint it is ≥h²/4−h. At E=D it is (u+2x)(h−x−2). Subtract the needed payment from (1−2/h) times this quantity; the difference exceeds
```
x(2h−3x−10−2u) −h+3−u.
```
For x=1 the expression is h−10−3u>0. For x≥2 use x<h/3 and u≤h/20 to get strict positivity. This forces D=h.

## Optimize the second hub and the placement

Now r=h+u. For the even order, if E≤h−1 the concave/fractional bounds on H yield U_H≥(u+1)(h−3) (the upper endpoint is E=h−1, the lower endpoint and the low-degree bound are larger). Even after multiplying by 1−2/h this is ≥(u+1)(h−5)>u(h−2)+2, exceeding the requested even correction. So E=h. For odd order, E=h is forbidden: the two saturated centers cannot be adjacent, and their two-vertex cut would contain 2h support edges, above the half-cut capacity 2h−1. If E≤h−2 the same bounds give U_H≥(u+2)(h−4), hence normalized ≥(u+2)(h−6)>(u+1)(h−3). Thus E=h−1.

Apply the hub ledger inside H to its E-edge star, with spare graph K of size u (even) or u+1 (odd). Let x_j denote counts local to the indicated hub, and write the original coefficients rather than normalized ones.
- **Odd.** For E=h−1 the H-only increment is at least 2(n−1)(u+1)(h−3), with equality precisely when K is a star or triangle entirely within the second leaves: each placement coefficient for crossing or exterior edges is positive, and a pairwise-intersecting nonempty K has U_K=0. The first hub then has zero residual placement cost exactly when the entire connected H lies inside N or outside it. Both have room.
- **Even.** The second hub center must be outside the first leaf set N. Intrinsic H cost is at least 2(n−1)u(h−2), plus 4 per spare edge entirely outside the second leaf set. The first placement cost is 4(h+u)−4a+2b+4L, with a the count of K edges wholly in N, b crossing edges, and L paths in H of length two with exactly one endpoint in N. If k second-star leaves are in N, then b≥k and L≥k(h−k). For k>0 the extra 2k+4k(h−k)≥2h>4u, making equality impossible. If k=0, all a edges paid four in the second hub ledger and this exactly cancels the first saving. Equality forces no crossing/one-sided path terms in either ledger, no additional exterior charge, and U_K=0. Thus all of K lies in one of the two leaf sets and is a star or triangle there. The underlying stars are disjoint.

Finally the exhibited supports are minimal for the switching-plus-reversal gauge. Singleton tests follow from degree ≤h. In even order the degrees alone certify all pairs. In the odd exterior case the two largest degrees sum to 2h−1. In the odd interior case, the two high-degree vertices are adjacent, and their cut contains only 2h−2 changed edges; all other pairs have degree sum at most 2h−1. All larger cuts up to complement and all complemented cuts have at least 2s capacity. This last gauge check is essential: imposing only a cap on the first hub does not yield the odd formula.

## Replay

Exact integer-ledger witnesses and finite coefficient inequalities; the symbolic estimates above cover the full stated range.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
let checks=0,packets=0;
for(let h=400;h<=950;h++)for(let u=1;u<=Math.floor(h/20);u++){
 const B=(u+1)*(h-3);
 ok((u+2)*(h-6)>B&& (u+1)*(h-5)>u*(h-2)+2,"residual endpoint");
 for(const x of [1,2,Math.floor((h-1)/3)]){
  const D=h-x,r=h+u+x;
  ok((1-2/h)*(r-D)*(D-2)-x*(u+x+2)>B,"unsaturated endpoint");
  checks++;
 }
}
const codeN=(h,u,n)=>{
 const E=[],r=u+(n%2),a=n%2?1:h+1;
 for(let i=1;i<=h;i++)E.push([0,i]);
 for(let j=1;j<=h-(n%2);j++)E.push([a,a+j]);
 for(let j=1;j<=r;j++)E.push([a+1,a+1+j]);
 const c=Array.from({length:n},()=>new Set());
 for(const [i,j]of E)c[i].add(j),c[j].add(i);
 let U=E.length*(E.length-1)/2-c.reduce((t,x)=>t+x.size*(x.size-1)/2,0),P=0,C=0;
 const common=(i,j)=>[...c[i]].filter(v=>c[j].has(v)).length;
 for(const[i,j]of E)P+=(c[i].size-1)*(c[j].size-1)-common(i,j);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const m=common(i,j);C+=m*(m-1)/4;}
 const G=2*(n-5)*U+4*(P-2*C),first=2*(n-1)*(h+u)*(h-2);
 const wanted=n%2?2*(n-1)*(u+1)*(h-3):2*(n-1)*u*(h-2)+4*(h+u);
 ok(G===first+wanted,"ledger witness");packets++;
};
for(const h of [20,40,80,400,600])for(const n of [2*h+1,2*h+2])for(const u of [1,Math.floor(h/20)])codeN(h,u,n);
console.log({checks,packets});
```
