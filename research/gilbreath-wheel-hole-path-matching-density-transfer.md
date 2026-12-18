# Hole matching gives an exact visibility test for a prime wheel

The [Gilbreath overlap density clock](https://github.com/eliottcassidy2000/math/blob/4e6a6fdabb65fe6e5301ab517e4e1988da4af049/research/gilbreath-overlap-density-period-and-capped-simplex-profile.md) has a smaller local test. For an odd prime p, let H be the residues missed by the nonempty forced core and let E be the gap between copies of one checkpoint. Absorb the initial displacement into x, so a checkpoint covers the pair {x,x+E}. The core must already be admissible, so H is nonempty and proper.

If E=0, exhausting H requires exactly |H| checkpoints. Otherwise the cycle with step E, restricted to H, is a disjoint union of paths with vertex counts l_i. The exact exhaustion cost is Σ ceil(l_i/2), the number of holes minus the maximum matching size of this graph. A single pair cannot touch holes from different runs, and covers at most two within one. Pair consecutive holes in each run and cover any leftover singleton using one more checkpoint. Thus a wheel changes the local density precisely when that cost is at most the available checkpoint count. The number of holes alone cannot decide this.

There is also a two-state transfer for the exact signed polynomial Q(z)=Σ_(J⊂H)(−1)^|J| z^|J∪(J−E)| from the [inclusion–exclusion formula](https://github.com/eliottcassidy2000/math/blob/1630951b1f882420a7f00ab95f660a270a702234/research/gilbreath-hard-overlap-exact-multiplicity-by-residue-simplex.md). For E≠0 its exponent is the number of selected vertices plus the number of selected runs. On a path of length l, apply (a,b)→(a+b,−z²a−zb) l times, starting at (1,0); multiply the resulting a+b across the paths. The −z factor selects a vertex and the extra z opens a run. For E=0 take Q=(1−z)^|H|. Then p^k−Σ_j [z^j]Q(z) (p−j)^k is the local number of passing k-tuples. The transfer has polynomial degree at most p.

## Prime 23 acts in just one or two local addresses

With five free controls there are four checkpoints. With A first, prime 23 changes the leading coefficient only at half-spacing d≡8 mod 23: there are only seven holes, but the paths of lengths (5,2) need exactly four checkpoints. With B first the two addresses are d≡13 and 21, each with eight holes in paths of lengths (4,2,2) and (2,2,2,2), respectively.

```js
const A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12],p=23,mod=x=>(x%p+p)%p;
const out=[];
for(const [T,U] of [[A,B],[B,A]]){
 const row=[];
 for(let d=0;d<p;d++){
  const E=mod(d+U[6]-T[6]);
  const C=new Set([...T,...U.map(x=>d+x),...U.slice(0,2).map(x=>d+E+x)].map(mod));
  const H=new Set(Array.from({length:p},(_,i)=>i).filter(i=>!C.has(i)));
  const R=[];
  if(E)for(const b of H)if(!H.has(mod(b-E))){
   let j=b,n=0;while(H.has(j)){n++;j=mod(j+E);}R.push(n);
  }
  if(!E)for(const b of H)R.push(1);
  const k=R.reduce((s,x)=>s+Math.ceil(x/2),0);
  if(k>0&&k<=4)row.push([d,R.sort((a,b)=>b-a)]);
 }
 out.push(row);
}
if(JSON.stringify(out)!=="[[[8,[5,2]]],[[13,[4,2,2]],[21,[2,2,2,2]]]]")throw Error(out);
```

This is an exact local density computation, not a claim about consecutive primes.
