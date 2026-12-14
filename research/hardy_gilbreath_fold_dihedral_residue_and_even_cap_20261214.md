# A dihedral residue obstruction for shared Gilbreath folds

This extends the [capped-driver atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/181f29a54ab1df0224104da552a71dcbd6a7f364) and complements the archived two-amplitude Euclidean cooling construction, which designs a word rather than testing a fixed physical suffix. Here (F_e(x)=|x-e|) on nonnegative integers, all drivers are multiples of (g), and (S) is the cumulative driver sum.

**Fixed suffix invariant.** The unordered sign orbit of (x+S) modulo (2g) never changes. If (x\ge e), the next shifted height is (x+S). Otherwise it is (-x+S+2e\equiv -(x+S)\pmod{2g}), because both (S) and (e) are multiples of (g). Two starting heights in distinct sign orbits cannot merge, even under an arbitrarily long word on those drivers. For example `0,2` cannot merge under an all-even suffix, regardless of its length or charge; `1,3` pass the invariant and merge under driver 2. A suffix with all drivers zero is the identity.

**Exact design under a cap on the g-lattice.** Let (g\ge2), let (E\ge g) be the largest allowed driver (a multiple of (g)), and allow every multiple of (g) from 0 to (E). For a step-two interval:

- Singletons need zero folds.
- For two points (m-1,m+1), a reset exists exactly when (g\mid m); it then takes exactly `ceil(m/E)` folds. Necessity follows by comparing the two sign orbits modulo (2g): the difference 2 is nonzero, so the sum (2m) must vanish. With (m\) divisible by (g), use (E) as a translation while (m>E), then use the current midpoint to collapse. For the lower bound the top height decreases at most (E) per fold and the first collapse necessarily lands at height 1.
- Three or more points never collapse for (g\ge3); the first three give three distinct residues modulo (2g), whereas each sign orbit has at most two. For (g=2) an even interval with at least two points never collapses (residues 0 and 2 are distinct singleton sign orbits).

It remains to handle the normalized odd interval `{1,3,...,b}` with (g=2). The exact cost is
```
q = max(0, ceil((b-(2E-1))/E)); D = b-qE
cost = q + ceil(log2((D+1)/2)).
```
Before each of the first (q) folds the ceiling is above (2E-1); a legal nonzero driver is inside the interval, so the bottom stays at 1, and the ceiling drops by at most (E). Repeating (E) attains that drop. Once the ceiling is (D\le2E-1), put (N=(D+1)/2). A legal even driver nearest (N) maps the interval onto exactly `ceil(N/2)` odd heights with bottom 1. If (N) is even, use (e=N); if (N>1) is odd, use (e=N-1). Repeat. The first-stage point-count lower bound and the fact that an absolute fold has at most two preimages for one height prove optimality.

The distinction matters in the prime array: even drivers can erase odd uncertainty (as on the leading odd rail) yet provably cannot erase adjacent even uncertainties. Use the gcd of an **actual common suffix** to rule out proposed merges; the criterion does not supply such a suffix, certify an anchor, or prove Gilbreath. An allowed-alphabet reset does not imply the same word occurs on the physical tape.

## Replay

Independent BFS on actual height sets verifies 5,890 cap/interval cases in the stated scopes. An additional 1,512 transitions check the residue identity.

```js
let n=0, fixed=0;
function predict(a,b,g,E){
 const N=1+(b-a)/2;if(N===1)return 0;
 if(N===2) return ((a+b)/2)%g===0?Math.ceil((a+b)/(2*E)):Infinity;
 if(g>=3||a%2===0)return Infinity;
 if(a!==1) return null;
 const q=Math.max(0,Math.ceil((b-2*E+1)/E));
 return q+Math.ceil(Math.log2((b-q*E+1)/2));
}
for(let g=2;g<=7;g++)for(let k=1;k<=5;k++)for(let a=0;a<=12;a++)for(let N=1;N<=16;N++){
 const E=g*k,b=a+2*(N-1),want=predict(a,b,g,E);
 if(want===null)continue;
 const start=Array.from({length:N},(_,i)=>a+2*i),Q=[[start,0]],seen=new Set([start.join()]);let got=Infinity;
 for(let j=0;j<Q.length;j++){
  const [s,t]=Q[j];if(s.length===1){got=t;break;}
  for(let e=g;e<=E;e+=g){
   const z=[...new Set(s.map(x=>Math.abs(x-e)))].sort((x,y)=>x-y),key=z.join();
   if(!seen.has(key)){seen.add(key);Q.push([z,t+1]);}
  }
 }
 if(got!==want)throw Error(JSON.stringify([g,E,a,b,want,got]));n++;
}
for(let g=2;g<=7;g++)for(let x=0;x<=20;x++)for(let e=0;e<=3*g;e+=g)for(let S=0;S<=2*g;S+=g){
 const m=2*g,v=(x+S)%m,w=(Math.abs(x-e)+S+e)%m;
 if(v!==w&&(v+w)%m!==0)throw Error('orbit');fixed++;
}
console.log({n,fixed});
```
