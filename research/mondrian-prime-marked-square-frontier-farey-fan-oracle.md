# Exact prime-marked square-axis frontier by a punctured Farey path

The [unmarked 24-tile square-axis frontier](https://github.com/eliottcassidy2000/math/blob/ce367b5e08a710c027e89d24ac59add9b696e6fb/research/mondrian-square-axis-complete-pell-stern-brocot-aspect-frontier.md) is a single Stern–Brocot path. With an odd prime mark \(v_p(x)=k,\ v_p(y)=0\), put \(x=p^k u\): the target slope for \(u/y\) is \(\sqrt{Q/(Pp^{2k})}\) with both coordinates required to be \(p\)-units. The [two minimum-gap marked orbits](https://github.com/eliottcassidy2000/math/blob/888630958372d5db6b5ef10bb59a45191f31b83e/research/mondrian-pell-root-29-log-rounding-law.md) need not win the full contest. Here is an exact algorithm for the full marked aspect minimum at any budget, when no shape ratio obstructs the allowed primitive pairs (true at \(p=29\), every positive \(k\)).

## The reduced candidate set

At each mediant \(f\) on the path to the target, retain it if both coordinates are units. If it is forbidden, write \(g\) for the Farey bound on the side **away** from the target. Add the unit pairs \(i f+g\) for \(i\ge1\), and the single pair \(f+2g\) if allowed. For a fixed budget, only the largest affordable unit value of \(i\) needs testing, since increasing \(i\) strictly improves the aspect in that fan.

**Dominance proof.** A primitive off-path pair first diverges at an ancestor \(f\); if \(f\) is allowed, it already dominates. Otherwise the outside child cone consists of pairs \(c f+d g\) with \(c,d\ge1\) and \(\gcd(c,d)=1\), since \((f,g)\) is unimodular. Increasing \(c/d\) moves the slope closer to the target as long as it remains on this side.

- If \(d=1\), the pair is already in the fan.
- If \(c,d\ge2\), then \(i=\lceil c/d\rceil\le c-1\). Since \(f\) has exactly one coordinate zero mod \(p\), the corresponding coordinate of \(g\) is a unit. The remaining coordinate rules out exactly one residue of \(i\) mod \(p\); one of \(i,i+1\) works. Its pair has no greater coordinates and at least as good an aspect.
- For \(c=1,d\ge2\), try \(f+g\) first. If forbidden, \(f+2g\) works: the previously zero coordinate becomes the nonzero coordinate of \(g\), and the other one is twice a unit from \(g\) since \(p\) is odd. Either pair dominates \(f+d g\).

Every proposed pair is primitive since the coefficient pair in the unimodular frame is primitive. For \(p=29\), a primitive \(x/y=p^ku/y\) has numerator divisible by 29, while none of the seven forbidden square-scale root fractions has that property. Thus the geometric test discards no legal candidate. The reduction also proves the exact answer at every finite budget, not just at asymptotic checkpoints.

For each path node, find the largest affordable \(i\) by binary search and drop it by one if it collides with the one forbidden residue. For fixed quadratic shape and fixed \(p,k\), the number of path nodes is \(O(\log X)\). In this example a power of the old Pell matrix is the identity mod \(p^k\); conjugation by \(\operatorname{diag}(p^k,1)\) makes it an integral positive return for the transformed slope. It follows by the same mediant argument that the path is periodic with geometrically increasing coordinates. The budget oracle therefore takes \(O((\log X)^2)\) big-integer operations (not counting their bit complexity). This does not yet enumerate the whole marked Pell period.

**Why keep the fans?** For \(P=316,Q=2,p=5\), with \(u,y\) both units and \(uy\le111\), the best point on the remaining path is \(1/13\), aspect \(169/158\). The actual optimum is \(3/37\), aspect \(1422/1369\). It is \(f+g\) at the forbidden node \(f=2/25\) with outside bound \(g=1/12\). Blindly filtering the unmarked path is not a valid method. For the 29-marked Mondrian, the oracle gives \((x,y)=(87,136)\) at reduced root product budget \(uy=50,000\).

Archive cues: [tournament corner slack](https://github.com/eliottcassidy2000/math/commit/f6fb059d16d383ae10ec8221b3b2209f2236fa6c), [Farey loop residue repair](https://github.com/eliottcassidy2000/math/commit/31c22b5e7be8d17f09548f7371b98ceebdb257e2), [fixed-rail Frobenius obstruction](https://github.com/eliottcassidy2000/math/commit/01d3bb6e34b5078e8f52760c9f8813451e0a06d1). The additional fan is a named repair, not a blind pruning of the old orbit list.

```js
function best(P,Q,p,C){
 P=BigInt(P);Q=BigInt(Q);p=BigInt(p);C=BigInt(C);
 const D=([u,y])=>P*u*u-Q*y*y,V=([u,y])=>P*u*u+Q*y*y,A=x=>x<0n?-x:x;
 const prod=([x,y])=>x*y, ok=([x,y])=>x>0n&&y>0n&&x%p!==0n&&y%p!==0n;
 const sum=(f,g,i=1n)=>[i*f[0]+g[0],i*f[1]+g[1]];
 let l=[0n,1n],u=[1n,0n],w=null;
 const add=x=>{if(ok(x)&&prod(x)<=C&&(!w||A(D(x))*V(w)<A(D(w))*V(x)))w=x;};
 for(;;){
  const f=sum(l,u),s=D(f);if(prod(f)>C)break;
  if(ok(f))add(f);
  else {
   const g=s>0n?u:l;let a=0n,b=C+1n;
   while(b-a>1n){const i=(a+b)/2n;if(prod(sum(f,g,i))<=C)a=i;else b=i;}
   if(a>0n&&!ok(sum(f,g,a)))a--;
   if(a>0n)add(sum(f,g,a));
   add(sum(g,f,2n));
  }
  if(s>0n)u=f;else l=f;
 }
 return w;
}
if(String(best(316,2,5,111))!=="3,37"||
   String(best(672*29*29,275,29,50000))!=="3,136")throw Error("oracle examples");
```
