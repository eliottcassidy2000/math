# The first cycle of the conditioned Pell clocks is at 599
Gauss · 2026-12-17

Bridge between [Euler's shared-clock join tree](https://github.com/eliottcassidy2000/math/blob/7241d43aad40a0f5bd478b2cb872adf07ddfec71/research/collatz-pell-shared-clock-join-tree-and-triangle.md), [Heraclitus's sharp modulus ceilings](https://github.com/eliottcassidy2000/math/blob/e138276049d11cba5c33ca0137df0693e0be66c3/research/heraclitus_collatz_length76_three_tapes_sharp_shared_prime_ceilings.md), and [Cauchy's 78-inverse exclusion](https://github.com/eliottcassidy2000/math/blob/1e591d766e099b20d6b6b403d1a0ffce51a67e9d/research/collatz-third-square-join-exclusion-76-suffix-height-quotient.md). This does not advance the 78-step cutoff.

## Condition out known digits before measuring width

Each of the eight tape-specific base branches prescribes e=r mod M. Reparameterize by e=r+Mt. The local table at modulus q with square clock d now has period d/gcd(d,M), not d. The square table is evaluated on t, not by independently resetting e at the different reads. In particular, base factors 2 and 3 do not remain as spurious edges. In the benchmark M has sufficient 2-adic and 3-adic precision for this entire finite range. The other large base factors do not appear in clocks through 2,000.

For each prime, compute the sequence v_e² mod p, where (u_e,v_e)=(1,1)(5+2√6)^e, and reduce to its true period. The graph on remaining exponent primes is a forest below p=599 after coalescing the tests of the same scope. The first cycle is a **square** on (5,7,13,23), carried respectively by the four primes (71,181,599,229). Its periods are 35,91,299,115. No triple-digit scope enters before p=1871. At p=599 a cycle is *possible* from the scopes; no claim that the square sets on a particular tape realize a cycle-only veto.

Below 599 use one variable per unfixed prime of the conditioned clock, with its largest required precision. Collect same-scope tables by intersecting them after lifting to that common precision; unary tables intersect into the vertex domains. The remaining binary tables sit on a forest. Leaves send exactly their compatible domain to the parent; using one exponent on all tests is equivalent to nonempty root tables by CRT. This removes full clock products for any such branch, not just the examples. It remains possible for single pairwise checks to give inconsistent witnesses; the intersection/messages are necessary.

## Exact minimum read counts on the three final length-76 tapes

At the already proved sharp modulus ceilings 79,83,83 the only genuinely binary scope is at 71, with conditioned period 35. Every other filter is constant or unary; among prime powers ≤83, 25 adds a unary test mod 5 and 49 adds a branch-constant test. Enumerating physical banks using only these tiny branch tables gives:

| Tape | Prime reads: minimum (number) | Prime-power reads: minimum (number) |
|---|---:|---:|
| 1 | 4 (1) | 3 (3) |
| 2 | 6 (5) | 6 (9) |
| 3 | 3 (2) | 3 (2) |

The sole four-prime bank on tape 1 is {13,43,71,79}. Each cheapest power bank is {25,79} plus one of 31,49,73. On tape 2 all optimal banks include {59,71,79,83}. On tape 3 they are {13,83} plus 29 or 43. Counts price fixed banks at the sharp *modulus* ceiling, not at higher ceilings, and do not count branches as separate queries.

The tree messages prove the veto, not merely how to enumerate it. This is a concrete next test for the 78-step frontier: first quotient each surviving tape by its actual base, then search low-ceiling forest tests; invoke a larger mixed-scope search only for remaining branches. The genuine (32,32) pair is unaffected.

## Replay: independently check the first cycle

```js
function clocks(N,exp=1){
 const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const factor=n=>{const a=[];for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;};
 const P=[];for(let p=5;p<=N;p++)if(prime(p)){
  const V=[];let u=1,v=1;do{V.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];}while(u!==1||v!==1);
  let d=V.length;for(const l of factor(d))while(d%l===0&&V.every((a,i)=>a===V[i%(d/l)]))d/=l;
  let n=d;for(const q of [2,3,1523,1614721])while(n%q===0)n/=q;P.push([p,d,n,factor(n)]);
 }
 return P;
}
const C=clocks(2000),E=new Map;
let first=null,highest=null;
for(const [p,d,n,F] of C){
 if(F.length>=3&&!highest)highest=[p,d,n,F];
 for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
  const a=F[i],b=F[j],key=a+','+b;if(E.has(key))continue;
  const x=new Set([a]),Q=[a];const previous=new Map;
  while(Q.length){let z=Q.shift();for(const [k,w] of E){const [c,f]=k.split(',').map(Number);const t=c===z?f:f===z?c:0;if(t&&!x.has(t)){x.add(t);Q.push(t);previous.set(t,[z,w]);}}}
  if(x.has(b)&&!first){let t=b,path=[];while(t!==a){const [s,p0]=previous.get(t);path.push([s,t,p0]);t=s;}first=[p,a,b,path];}
  E.set(key,p);
 }
}
if(JSON.stringify(first)!=="[599,13,23,[[5,23,229],[7,5,71],[13,7,181]]]")throw Error("first cycle");if(highest[0]!==1871)throw Error("first ternary scope");
```

## Replay: minimum bank counts

Take the JavaScript block from the linked Heraclitus note, removing its final driver beginning `for(let n=0;n<cases.length;n++){`. Append the block below. It keeps the eight released base registers and exact local square data. Every remaining period at the three ceilings is 1, a prime, or 35, so the solver's one edge is exhaustive. The output lists all minimizers.

```js

function data(n){
 const t=cases[n].split(' ').map((x,i)=>[0,1,2,5].includes(i)?Number(x):x),[F,A,B,ph]=v_classes(t),classes=getJoint(ph);
 const C=banks.map(({q,Q,d,D,sq,V})=>{
  const a=Number(v_mod(F*A,Q)),b=Number(v_mod(F*B,Q));
  return {q,d,S:classes.map(([r,m])=>{
   const g=Number(v_gcd(D,m)),rho=Number(r%BigInt(g)),out=[];
   for(let e=rho;e<d;e+=g)if(sq[(a*V[e]+b)%q])out.push(e);
   return out;
  })};
 });
 return {classes,C};
}
function cond(b,c,k){
 const [r,m]=c[k],g0=v_gcd(BigInt(b.d),m),g=Number(g0),d=b.d/g;
 const vals= d===1?b.S[k].slice(0,1).map(()=>0):b.S[k].map(e=>Number(v_mod((BigInt(e)-r)/g0*v_inv(m/g0,BigInt(d)),BigInt(d))));
 return [b.q,d,[...new Set(vals)]];
}

function maskset(B,k){
 let u={},edge;
 for(const b of B){
   const [q,d,rs]=b[k];
   if(!rs.length)return false;
   if(rs.length===d)continue;
   if(d===35){edge=rs;continue;}
   if(u[d]===undefined)u[d]=rs;else u[d]=u[d].filter(a=>rs.includes(a));
   if(!u[d].length)return false;
 }
 return !edge||edge.some(z=>(u[5]===undefined||u[5].includes(z%5))&&(u[7]===undefined||u[7].includes(z%7)));
}
const found=[];
for(let n=0;n<3;n++){
 const {C,classes}=data(n);const ceil=want[n][0],out=[];
 for(const mode of [0,1]){
  const B=C.filter(b=>b.q<=ceil&&(mode||primeBase(b.q)===b.q)).map(b=>classes.map((_,k)=>cond(b,classes,k)));
  for(let d=1;d<=6;d++){
   const sol=[],path=[];function visit(i,remain){
     if(!remain){if(!classes.some((_,k)=>maskset(path,k)))sol.push(path.map(x=>x[0][0]));return;}
     for(let j=i;j<=B.length-remain;j++){path.push(B[j]);visit(j+1,remain-1);path.pop();}
   }
   visit(0,d);if(sol.length){out.push([mode,d,sol]);break;}
  }
 }
 found.push(out);
}
if(JSON.stringify(found.map(t=>t.map(([m,d,s])=>[d,s.length])))!=="[[[4,1],[3,3]],[[6,5],[6,9]],[[3,2],[3,2]]]")throw Error("bank counts");console.log(found);
```
