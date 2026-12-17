# Two split guards: the separate orientation frontiers

In [Heraclitus's four-cross-hole chart](https://github.com/eliottcassidy2000/math/blob/8465591f9c259a983f3f0b3314d8be7e264810ba/research/heraclitus-gilbreath-shared-wheel-cross-holes-guard-size-tradeoff.md), keep both starts in the same phase modulo 19#, and write their positive separation as k·19#. With two new primes the sharp breakpoints (k → best maximum prime) **when the orientation is prescribed** are:

- A first: 1 → 761, 6 → 107, 24 → 67, 48 → 61, 137 → 59, 147 → 53, 186 → 47, 398 → 31.
- B first: 1 → 538871, 2 → 47, 67 → 31.

Allowing either orientation collapses this to the [three-point frontier](https://github.com/eliottcassidy2000/math/blob/e8d843d234f0e74f5b425a5a5b76435e0760e3ae/research/gilbreath-cross-hole-two-guards-complete-separation-pareto.md). The separation can be larger for a prescribed layout: the optimum cap 31 needs its 398th phase with A first but only its 67th with B first.

Why finite: each guard covers one hole per side because the within-side differences are 4 and 70. To pair holes x and y the new prime must divide k·19#+y−x, and x and y must individually avoid the required residues on their respective sides. At p=23,29 the A hole 84 collides with required offsets 176 and 26 respectively. Thus no cap below 31 works, and the census can stop at the first 31 in either order. The two guard primes must be distinct; their residue prescriptions combine by CRT. This does not guard the other unordered cells or establish a prime window.

```js
const A=[0,2,6,14,26,92,96,104,170,174,176],B=[0,2,6,14,80,84,92,104,170,174,176],P=9699690;
function pf(n){const r=[];for(let q=2;q<=n/q;q++)if(n%q===0){r.push(q);while(n%q===0)n/=q;}if(n>1)r.push(n);return r;}
function scan(a,b,n){
 const X=b.filter(x=>!a.includes(x)),Y=a.filter(y=>!b.includes(y));let best=Infinity,f=[];
 const pair=(x,y,k)=>pf(Math.abs(P*k+y-x)).filter(p=>p>19&&a.every(t=>(t-x)%p!==0)&&b.every(t=>(t-y)%p!==0));
 for(let k=1;k<=n;k++)for(const [y,z] of [Y,Y.slice().reverse()])
  for(const p of pair(X[0],y,k))for(const q of pair(X[1],z,k))if(p!==q&&Math.max(p,q)<best){
   best=Math.max(p,q);if(f.at(-1)?.[0]===k)f.pop();f.push([k,best,p,q,X[0],y,X[1],z]);
  }
 return f;
}
if(JSON.stringify([scan(A,B,398),scan(B,A,67)])!=="[[[1,761,761,271,80,96,84,26],[6,107,107,73,80,96,84,26],[24,67,41,67,80,26,84,96],[48,61,23,61,80,96,84,26],[137,59,29,59,80,96,84,26],[147,53,41,53,80,26,84,96],[186,47,23,47,80,96,84,26],[398,31,29,31,80,96,84,26]],[[1,538871,23,538871,26,80,96,84],[2,47,47,43,26,84,96,80],[67,31,31,23,26,84,96,80]]]")throw Error('frontier');
for(const p of [23,29])if(!A.some(x=>(84-x)%p===0))throw Error('cap lower bound');
```
