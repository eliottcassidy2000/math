# The five-port CRT residual splits into sign strata; one complement suffices

The [93.4111% five-port certificate](https://github.com/eliottcassidy2000/math/commit/8ab38a1b81e2cb41573d06074172fef9656e3209) checks all refinements of a forced factor multiset by a finite automaton. The [complementary-pair work](https://github.com/eliottcassidy2000/math/commit/3148ed71cc397874b94cdd6348235e63b4392a12) points to an even smaller exact test for this formal model: **no guessed factor is needed**. This makes a separate sign classification of the residual easy.

## One known complementary divisor

Write x=(p+q)/4 and let F be the product of marked factor copies, so F divides x. Let S be the set of ratios of divisor residues of F, and t=x/F mod q, which is known from p mod q and F. All the quotients in S·{1,t,t⁻¹} occur among divisors of x: use the marked copies, together with either the entire complementary divisor or none of it. Thus the row is guaranteed if that set hits any one of −1, −p, −p⁻¹. Conversely, if this set misses, the marked multiset with the complement treated as **one formal copy of its known residue** is a failing formal box. If t=1, omit the extra copy. Therefore the one-complement test is optimal over formal refinements constrained only by the seed and aggregate residue. It need not be optimal for actual primes, since the bad formal refinement may not be realized. The pair test has the same result: the aggregate quotient survives every split, and choosing the entire complement as one of the guesses recovers it.

This direct computation matches all 13,632 port/seed/input choices counted in the five-port program, and reproduces its combined CRT miss count. Its additional output is a sign label on every residual class.

## Which CRT misses can still be all-square?

Fix the same small-prime and auxiliary bookkeeping as in the 93.4111% bank. At any row, failure can be all-square only if the port residue p is square **and** every named factor is square. Otherwise that row is forced mixed. Split the per-port missed residues into these two classes, and take the joint products of the two counts conditional on the common phase. The following shares are relative to the full hard progression, not shares of actual failures.

| Forced mixed ports | Uncertified reduced classes | Relative share |
|---:|---:|---:|
| 0 | 13,867,423,046,400 | 1.323302% |
| 1 | 27,203,442,215,900 | 2.595896% |
| 2 | 20,017,514,279,006 | 1.910177% |
| 3 | 6,873,922,000,217 | 0.655946% |
| 4 | 1,046,666,202,962 | 0.099878% |
| 5 | 38,720,448,388 | 0.003695% |

The denominator is 1,047,940,540,416,000. Only about 20.084% of the previous modular misses lie in phases permitting all five rows to be all-square. For an actual failed row at a **forced mixed** safe port, the quotient stabilizer is trivial: it cannot contain the involution, and the whole square subgroup cannot stabilize a set meeting both parities and missing the involution. Hence the [fixed-phase stabilizer sieve](https://github.com/eliottcassidy2000/math/commit/6f79641020679a4e9c25b80eb65a80a05b0e2b9e) removes all but a bounded number of prime-factor copies outside residue 1 at that port. If p is not congruent to 1 modulo q, the involution and the two side targets occupy distinct residues (the p=−1 row has already succeeded), and at most r−2 copies are outside the stabilizer. At p=1 use r−1. Marked active copies can be subtracted from those budgets. Thus for each fixed set U of forced mixed ports the logarithmic sieve dimension is at least
```
7/2 + sum_{q in U} (1/2 - 1/(q-1)).
```
Primality of the input supplies the initial 1. This holds also when the input residue is square but an auxiliary factor is nonsquare. These are necessary conditions on actual failures, not their densities.

## Growing observation budget: the all-square-permitted phase core

Now retain the five ports and observe the input residues at all auxiliary primes ℓ≤Y not already fixed by the coprime base phases. For ℓ larger than all port differences, the forbidden input residues −q are distinct. A row forbids its class exactly when ℓ is a nonsquare modulo q, because that class forces a nonsquare divisor into the row. Thus the probability that none of the rows is forced mixed is multiplied, at ℓ, by 1−c_ℓ/(ℓ−1), where c_ℓ is the number of the five ports at which ℓ is nonsquare. At smaller auxiliary primes use the cardinality of the actual union of residues. The other factor is the probability that all five input residues are square and no already observed seed is mixed; it is positive (the original all-square seeds and p≡1 at the ports are compatible). The [Mertens theorem in fixed progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives, by taking logs of the product, a positive constant times (log Y)^(-5/2), since each individual nonsquare indicator contributes one half to the exponent and the quadratic product errors are summable. Requiring this for only a fixed subfamily T changes the exponent to |T|/2. Take the input-prime density with the auxiliary moduli fixed before letting Y grow. Neither this phase asymptotic nor the sharper sieve proves that any genuine all-square failures are absent.

## Replay

```js
const ports=[[11,[3],2],[23,[2,3],5],[47,[2,3],5],[59,[3,5],2],[83,[3,7],2]];
const core=[2,3,5,7], A=840*210, aux=[13,17,19,31];
function div(a,q,primes){const N=(a+q)/4, x=[];for(const p of primes){let h=A/4;
 for(let z=p;h%p===0;z*=p,h/=p){if(N%z!==0)break;x.push(p);}
 }return x;}
function pc(x){let s=0;for(;x;x&=x-1n)s++;return s;}
function models(use){
 const types=ports.map(()=>new Map()), phases=[];
 const cats=use.map(p=>[...Array(p-1)].map((_,i)=>i+1).reduce((M,a)=>{
   const mask=ports.reduce((m,q,i)=>m|(+( (a+q[0])%p===0 )<<i),0);
   M.set(mask,(M.get(mask)??0)+1);return M;
 },new Map()));
 function rec(k,bank,n){
   if(k<use.length){for(const [mask,v] of cats[k])rec(k+1,bank.map((a,i)=>mask>>i&1?[...a,use[k]]:a),n*v);return;}
   const rows=bank.map((f,i)=>{const key=f.join(',');const M=types[i];if(!M.has(key))M.set(key,{f,miss:0n,base:0});return M.get(key);});
   phases.push([rows,n]);
 }
 for(let a=1;a<A;a+=840)rec(0,ports.map(p=>div(a,p[0],core)),1);
 const details=[];
 for(let j=0;j<ports.length;j++){
  const [q,seed,g]=ports[j], n=q-1,r=n/2,F=(1n<<BigInt(n))-1n,v=[1];
  for(let i=1;i<n;i++)v.push(v[i-1]*g%q);
  if(new Set(v).size!==n)throw Error("generator");
  const L=new Map(v.map((x,i)=>[x,i]));
  const R=(x,k)=>((x<<BigInt(k))|(x>>BigInt(n-k)))&F,T=(x,a)=>x|R(x,a)|R(x,n-a);
  const H=v.reduce((D,x,i)=>i%2?D:D|(1n<<BigInt(i)),0n);
  for(const t of types[j].values()){
   const ex=t.f.map(x=>L.get(x%q));if(ex.some(a=>a===undefined))throw Error("undefined log");
   const Q=ex.reduce(T,1n), shift=(L.get(4)+ex.reduce((x,a)=>x+a,0))%n;
   t.n=0;
   for(let P=0;P<n;P++){
    const X=T(Q,(P-shift+n)%n);
    if(!(X&(1n<<BigInt(r)))&&!(X&(1n<<BigInt((r+P)%n))))t.n++;
   }
  }
  details.push([q,0,0,types[j].size,[...types[j].values()].map(t=>[t.f.join(','),t.n])]);
 }
 let den=0n,miss=0n;
 for(const [t,h] of phases){miss+=BigInt(h)*t.reduce((z,a)=>z*BigInt(a.n),1n);den+=BigInt(h);}
 return {phase:phases.length,den:String(den*ports.reduce((z,a)=>z*BigInt(a[0]-1),1n)),miss:String(miss),details};
}

function profile(details,use=[13,17,19,31]){
 const maps=details.map(d=>new Map(d[4])), qs=[11,23,47,59,83], A=176400, U=[2,3,5,7];
 const qr=(a,q)=>!!Array.from({length:(q-1)/2},(_,i)=>i+1).find(i=>i*i%q===a%q);
 const div=(a,q)=>{let x=(a+q)/4,f=[];for(const p of U){let h=A/4;for(let z=p;h%p===0;z*=p,h/=p){if(x%z!==0)break;f.push(p);}}return f;};
 const cats=use.map(p=>[...Array(p-1)].map((_,i)=>i+1).reduce((M,a)=>{const k=qs.reduce((m,q,i)=>m|((+((a+q)%p===0))<<i),0);M.set(k,(M.get(k)??0)+1);return M;},new Map()));
 const C=Array(32).fill(0n); let D=0n;
 function rec(k,fs,h){
   if(k<use.length){for(const [mask,v] of cats[k])rec(k+1,fs.map((a,i)=>mask>>i&1?[...a,use[k]]:a),h*BigInt(v));return;}
   D+=h;
   const rows=fs.map((f,i)=>{const q=qs[i],n=maps[i].get(f.join(',')),square=f.every(a=>qr(a,q))?(q-1)/2:0;return [square,n-square];});
   for(let k=0;k<32;k++)C[k]+=h*rows.reduce((p,x,i)=>p*BigInt(x[k>>i&1]),1n);
 }
 for(let a=1;a<A;a+=840)rec(0,qs.map(q=>div(a,q)),1n);
 const den=D*qs.reduce((p,q)=>p*BigInt(q-1),1n), counts=Array(6).fill(0n);
 C.forEach((c,k)=>counts[k.toString(2).split('1').length-1]+=c);
 return {den:String(den),counts:counts.map(String), byMask:C.map(String),forces:qs.map((q,i)=>C.reduce((s,c,k)=>s+(k>>i&1?c:0n),0n)).map(String)};
}
const z=models([13,17,19,31]),u=profile(z.details);
if(z.miss!=='69047688192873'||u.den!=='1047940540416000'||u.counts.join()!==
 '13867423046400,27203442215900,20017514279006,6873922000217,1046666202962,38720448388')throw Error('phase split');
console.log(u);
```
