# A single Gilbreath guard with sharp bounded-error scales

Scope: exact for finite nonnegative integer tapes. The odd-wall case includes the prime-2 cone, but the statements do not bound its actual heights. Erdős independently found the noiseless off-lattice guard; this extends it to the sharp error/scale tradeoff. Ramanujan's many-guard result handles arbitrary corruptions and is a different model.

Let D be absolute adjacent difference, x_t the left entry of D^t(a), and prepend c to the q-scaled tape q a, q a positive integer scale. Its suffix at depth t is q D^t(a), so subtraction of the two row masses reads its one extra cell g_t. In particular
```
g_0=c,   g_(t+1)=|q x_t - g_t|.
```
We allow an integer error of magnitude at most e in **each mass difference**. If each constituent mass comes with its own error budget, add those two budgets first.

## Full integer wall: minimal scale q = 4e+3
Use c=e+1. Since the current g is known after correction, the next value lies in residues ±g mod q, which are always ±c. Their nearest separation on the integer line is min(2c mod q, q−(2c mod q)) = 2e+1. Each of the two residue classes also has internal spacing q. There is consequently exactly one candidate integer within e of the report. Of g+g' and g−g', exactly one is divisible by q, and it equals q x_t. Induct from the exact initial mark.

If the two residue classes are distinct, every smaller scale has their minimum spacing at most 2e: for q≤4e+1 use floor(q/2), and for q=4e+2 the antipodal difference 2e+1 is odd, so unavailable as 2c mod q. If the classes coincide, the two reflected inputs can give the same exact distance. These collisions occur in actual sequences of this tape model, not just in a relaxed residue bank: make g large via a common first x, then both residue classes occur as output distances in [0,g] with admissible nonnegative x, where a pair at minimum spacing can be chosen. Two successive desired boundary values x,y are realized by the seed (x,x+y), so the final-depth reports can be made identical under the noise budget.

## Full positive odd wall: minimal scale q = 2e+2
Use c=e+1 again. The two residues for the next read become ±(q−g) modulo 2q. Their cross-spacing is 2 min(c mod q,q−(c mod q)) at every depth: the update g↦±(q−g) preserves that quantity. With this choice of q and c the spacing is q=2e+2, and within a class it is 2q. Round first, then select the unique g±g' that is q modulo 2q. All required nonnegative x are positive odd. At smaller q, the cross-spacing is even and at most 2e. A large common odd input reaches a guard height where both classes occur in [0,g], with an exact collision if the classes coincide. Positive odd left-boundary paths, including those with x_0=1, are realizable with a synthetic seed starting odd and then even: when appending a new rightmost entry, work back from the desired next apex along the right edge, adding the known left parent at each step. The first sum is odd plus odd, and the remaining left parents on that edge are even.

## Just the first-failure bit: minimal scale q = e+1 for the zero-guard pooled statistic
Use the unscaled zero-guard idea of Lagrange, with scale q. Write g_t=q h_t. On a positive odd wall, h_t has parity t; hence
```
B=sum over t=1..N of [g_t − q*(t mod 2)]
```
is a nonnegative multiple of 2q. It is zero if all x_t=1, and at the first failure x_t≥3 the outgoing guard is at least two units above its parity minimum. The exact statistic therefore has a 2q gap. A single final report of B within ±e determines safety when q=e+1. In this pooled zero-guard model the scale is sharp: the two tapes (1,0) and (1,4) have paths (1,1) and (1,3) and budgets 0 and 2q. This does not handle arbitrary replacement of a report or a budget e accumulated independently at each depth; those are different error models.

## Sources and replay
- [Euclid's two marks](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md)
- [Erdős's noiseless third guard](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md)
- [Lagrange's zero guard](https://github.com/eliottcassidy2000/math/blob/e4af43ec93359426b4192e5a764cae2b0c93b44e/research/gilbreath-one-guard-linear-mass-certificate.md)
- [Ramanujan's arbitrary faults/erasures model](https://github.com/eliottcassidy2000/math/blob/92221fe50925b30e31038bf4cc5642af6ac976ac/research/ramanujan_gilbreath_marked_guard_exact_fault_budget.md)

Node.js replay: 19,530 general tapes and 1,796,880 noisy general reads; additionally 359,360 noisy odd reads and 89,840 pooled-budget checks.

```js
const check=(x,msg)=>{if(!x)throw Error(msg)};
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const sum=a=>a.reduce((s,v)=>s+v,0);
let count=0, noisy=0;
for(let n=1;n<=6;n++){
 function visit(a){
  if(a.length<n){for(let x=0;x<=4;x++)visit([...a,x]);return;}
  count++;
  for(let e=0;e<=3;e++){
   const q=4*e+3, c=e+1;let A=a.map(x=>q*x),B=[c,...A],g=c;
   while(A.length){
    const x=A[0]/q;A=fold(A);B=fold(B);
    const got=sum(B)-sum(A), r=g%q;
    check(got===Math.abs(q*x-g),'mass');
    for(let err=-e;err<=e;err++){
     const m=got+err,candidates=[];
     for(let y=Math.max(0,m-e);y<=m+e;y++)if(y%q===r||(y+r)%q===0)candidates.push(y);
     check(candidates.length===1&&candidates[0]===got,'noisy rails');
     const u=[g+got,g-got].filter(v=>v>=0&&v%q===0);
     check(u.length===1&&u[0]/q===x,'decode');noisy++;
    }g=got;
   }
  }
 }
 visit([]);
}
for(let e=0;e<=15;e++)for(let q=1;q<4*e+3;q++)for(let c=0;c<q;c++){
 const r=(2*c)%q;
 check(Math.min(r,q-r)<=2*e,'smaller radix');
}
let odd=0,cert=0;
for(let n=2;n<=6;n++){
 function test(a){
  if(a.length<n){for(let x=0;x<=8;x+=2)test([...a,x]);return;}
  for(let e=0;e<=3;e++){
   let q=2*e+2,g=e+1,row=a.slice(),z=0,budget=0,safe=true,depth=0;
   while(row.length){
    const x=row[0];check(x%2===1,'odd wall');
    const y=Math.abs(q*x-g),r=((q-g)%(2*q)+2*q)%(2*q);
    for(let err=-e;err<=e;err++){
     const m=y+err,c=[];for(let h=Math.max(0,m-e);h<=m+e;h++)if(h%(2*q)===r||(h+r)%(2*q)===0)c.push(h);
     check(c.length===1&&c[0]===y,'odd noise');
     const u=[g+y,g-y].filter(v=>v>=q&&v%(2*q)===q);
     check(u.length===1&&u[0]/q===x,'odd decode');odd++;
    }
    g=y;depth++;z=Math.abs((e+1)*x-z);budget+=z-((depth%2)*(e+1));
    safe=safe&&x===1;
    check((budget===0)===safe&&budget>=0&&budget%(2*(e+1))===0,'pooled budget');cert++;
    row=fold(row);
   }
  }
 }test([1]);
}
console.log({count,noisy,odd,cert});
```
