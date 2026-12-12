# Finite Gilbreath deletion repairs: dyadic periods and signed returns

2026-12-12. Applies to finitely many deletions from the 3-wheel, and more generally to finite-support normalized rows. Builds on [the bad double deletion](kaczynski_gilbreath_three_wheel_composite_deletion_exact_20261212.md) and complements [Shannon's binary periodic tail](https://github.com/eliottcassidy2000/math/commit/7ab62e41d536920e54d109951e60ac60db56db8b). Nonlinear columns can exceed the binary Pascal clock at the same width.

**Finite-support certificate.** Let a row be supported in F columns and bounded by M. Its eventual period divides 2^(F−1), and a periodic phase is reached by time M(2^(F−1)−1). The rightmost column is constant. Given a right neighbor eventually P-periodic, the preceding column sampled every P steps iterates the composition of f_a(x)=|x−a| for the P forcing values. This return is 1-Lipschitz. On any finite periodic orbit it is an isometry: iterating the Lipschitz inequalities around the orbit forces equality on every pair distance. An isometry of a finite subset of a line is identity or reflection, so after at most M returns the sampled column is on a cycle of length at most two. The full column has period dividing 2P. Sum the geometric transient bounds starting at the constant column.

**Signed return test.** Pick two scalar values l<u. If the interval between their evolving images ever strictly contains a fold center a, their distance strictly decreases, so they cannot exchange after one return. Otherwise the distance is preserved; the ordered pair flips exactly when the interval lies on the left side of a (endpoints at the center use their side). Doubling occurs on such a pair iff the final interval equals [l,u] and the number of flips is odd. It is not enough to record their unordered distance. One may always test a doubling on the two endpoints of the actual 2-cycle.

**Two exact examples.**
1. On the mod-6 wheel, deleting only 119 and 121 breaks the boundary at normalized depth 38. Deleting one more composite, 25, restores it at all depths. Its second difference row starts with 1 and has nonzero positions (0,6,7,35,37), of values (1,1,1,3,3). It lies on a 64-cycle with 48 leading ones and 16 leading zeros, with no leading 2. Thus deleting more actual composites can repair an existing failure.
2. In width six with bound eight, (0,2,7,0,0,8) lies on a genuine 16-cycle. The binary width-six Pascal operator has order eight, since (1+shift)^8=1+shift^8 and shift^6=0. Thus the higher nonlinear layer already carries an extra clock at width six.

Replay: the 3-wheel half-gaps are eventually alternating, so two differences leave a zero suffix. Truncation below only uses that suffix.

```js
const same=(a,b)=>String(a)===String(b);
const step=(a,fixed=false)=>a.slice(0,fixed?a.length:-1).map((x,i)=>Math.abs(x-(a[i+1]??0)));
function build(ds){
 let q=[3];for(let n=5;n<=200;n+=2)if(n%3&&!ds.includes(n))q.push(n);
 return q.slice(1).map((x,i)=>(x-q[i])/2);
}
let v=build([119,121]);
for(let j=0;j<38;j++){if(v[0]>1)throw Error('early failure');v=step(v);}
if(v[0]!==2)throw Error('bad double');
v=build([25,119,121]);
if(v[0]>1||step(v)[0]>1)throw Error('early repaired');v=step(step(v));
while(v.length>1&&v.at(-1)===0)v.pop();
let z=v,count=0;
for(let j=0;j<64;j++){
 if(z[0]>1)throw Error('repair');count+=z[0];
 z=step(z,true);if(j<63&&same(v,z))throw Error('short cycle');
}
if(!same(v,z)||count!==48)throw Error('returns');
v=[0,2,7,0,0,8];z=v;
for(let j=1;j<=16;j++){z=step(z,true);if(same(v,z)!==(j===16))throw Error('period 16');}
```

This gives a verified stopping rule for finite deletion experiments. Actual primes do not have a finite-support second difference row by anything shown here, and the full conjecture remains open.
