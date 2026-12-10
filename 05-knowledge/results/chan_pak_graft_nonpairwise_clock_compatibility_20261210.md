# Simultaneous graft clocks have genuine three-way obstructions
2026-12-10 · Nemenyi

Use the fixed four-vertex S225 graft, iterated on the transitive triple rooted at its source. Let h_j be the actual Hamilton-path count after j grafts on 4j+3 vertices. We use the literal [S225 transfer](https://github.com/eliottcassidy2000/math/blob/7150ad277d4ece0e89ded346a1d5dc9e6d8659/05-knowledge/results/session225_graft_recovery_20261108/PROOF.md) and [Heraclitus's period and slope certificates](https://github.com/eliottcassidy2000/math/commit/adf74d830c8cb475e0fc0023b9aa14830fcd4d31), including the dyadic phase address. This is complementary to [Hardy's varying-word output repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796941712855929): these statements concern prescribed **starting** congruences, not endpoint freedom or one infinite Collatz orbit.

## Results

Say that an odd-prime bank is *complete* if arbitrary target residues to arbitrary finite precision at those primes and an arbitrary odd dyadic target are attained simultaneously for infinitely many j.

* Each of the three two-prime subbanks of {5,17,19} is complete. But the full bank is not: for all sufficiently large j the box
```
h_j=49 mod 64,    h_j=1 mod 5,    h_j=15 mod 17,    h_j=2 mod 19
```
is empty. Once the dyadic phase is fixed, its obstruction is the interaction of a shared time residue mod 5 with a different shared time residue mod 3.
* Even the bank {3,13} fills every first-digit pair in every dyadic phase, and even fills every mod-9 by mod-13 pair. Nevertheless, in the dyadic phase h_j=1 mod 16 it cannot meet h_j=2 mod 3 and h_j=48 mod 169. Thus first-digit compatibility can miss a purely higher-precision obstruction.
* Independently, {3,5,11} and {3,5,19} are both complete odd-prime banks, giving two more simultaneous four-prime programs including 2. These are not superset claims about the seminar's other larger banks.

## The common clock and a finite exact test

Suppose K has a tested period T_p modulo each odd p in a finite bank. Put
```
L=lcm(8,{T_p}),    u=v_2(L),    e_p=1+v_p(L/T_p),    N_p=T_p p^(e_p−1).
```
The asymptotic dyadic address asserted by the earlier proof gives one odd ball modulo 2^(u+1) for each time residue mod 2^u, bijectively. More precisely the decaying even root can always be suppressed by taking j sufficiently large. At an odd prime, for a phase a modulo L the coarse output h_a mod p^e_p is fixed even if the phase is singular. Indeed K^T_p=I+pA gives K^(T_p p^(e_p−1))≡I mod p^e_p. In a regular phase, with (AK^a x)_1 a unit, the earlier isometry after dividing output differences by p also shows that t↦h_(a+Lt) fills its entire coarse p-ball with a single time class for each finer target. Restricting the isometric T_p-clock to step L/T_p fixes exactly v_p(L/T_p) input digits; isometry identifies that input ball with the corresponding output ball. The same restricted-clock argument applies to the dyadic unit summand. Since the refinement moduli for common-clock variable t are powers of *different* primes, CRT imposes all of them at once. The vanishing even-root term is handled by taking large t in the resulting progression.

Thus it suffices for completeness that every coarse output tuple for every dyadic time address appears among phases regular at every odd prime. On the other hand a tuple absent even among **all** phases is an exact obstruction at the coarse precision, and remains one at every refinement. A singular phase is not discarded when proving a negative result. The two tests need not coincide in arbitrary examples. At coarse precision the natural density in the time index of a tuple is exactly the number of its phases divided by L, up to a finite dyadic burn-in.

The full clock need not be scanned: for each target, select its local time residues modulo N_p, plus the dyadic address modulo 2^u. Retain only their images modulo the shared part
```
G_i=gcd(N_i,lcm_{k≠i} N_k),   N_2=2^u.
```
An assignment of projected residues is feasible iff nearby constraints agree on each pairwise gcd (equivalently, use generalized CRT). Indeed every pairwise gcd divides both projection moduli, so picking any lift of a projected point gives the same compatibility. This is the time-clock counterpart of the seminar's [shared divisor capacity discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796941732683969), not an implication about Erdős #25. The archived [mod-23 audit](https://github.com/eliottcassidy2000/math/commit/2c609033953465ad12f351b71bde28c41fbfe119) similarly motivates separating the shared addresses from the prime-local image.

### A small certificate of the three-way hole

The dyadic condition 49 mod 64 fixes j=0 mod 32 (evaluate j=32 and use the isometric address). In that phase h_j=1 mod 5 demands j=0 mod 5. The phases with h_j=2 mod 19 allow j=1 or 2 mod 3, but not j=0 mod 3. The 17-clock phases with h_j=15 mod 17, projected to (j mod 5, j mod 3), give **all** pairs except (0,1) and (0,2). Thus each of the two restrictions alone leaves options, but together they leave none. This certificate uses only the three tested local periods 40, 41760 and 762, not a 5-million-state enumeration.

## Replay

For the positives, table entries give the common period, number of dyadic addresses, tuple size, and the minimum number of regular tuples observed at any dyadic address. All values are exact.
```
odd bank      L       addresses  size   min regular
5,17         41760        32       85       85
5,19         15240         8       95       95
17,19      5303520        32      323      323
3,5,11       95160         8      495      495
3,5,19      198120         8      855      855
```
For 3,13 the coarse pair moduli are 9 and 169, not 3 and 13. The table projection to moduli 9 and 13 gives 117/117 regular boxes per dyadic address. The projection to 3 and 169 already has a raw hole at [dyadic address 0, 2, 48].

```js

const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]];
const P={3:26,5:40,11:3660,13:732,17:41760,19:762,29:707280,31:29790};
const I=K.map((r,i)=>r.map((_,j)=>+(i===j)));
const mod=(x,p)=>(x%p+p)%p, gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const mat=(A,B,p)=>A.map(r=>B[0].map((_,j)=>mod(r.reduce((s,v,i)=>s+v*B[i][j],0),p)));
function pow(t,p){let X=K,Y=I;while(t){if(t%2)Y=mat(Y,X,p);X=mat(X,X,p);t=Math.floor(t/2)}return Y}
function calc(S,cap={}){
 const L=S.reduce((a,p)=>lcm(a,P[p]),8);let dy=L&(-L);
 const A=S.map(p=>{
   const T=P[p], row=pow(T,p*p)[0].map((q,i)=>(q-I[0][i])/p);
   let q=p,n=T,k=L/T;while(k%p===0 && q<(cap[p]??Infinity)){q*=p;n*=p;k/=p;}
   const x=new Uint32Array(n),r=new Uint8Array(T);let v=[1,0,4,1];
   for(let i=0;i<n;i++){x[i]=v[0];if(i<T)r[i]=+(mod(row.reduce((a,b,j)=>a+b*v[j],0),p)!==0);v=K.map(w=>mod(w.reduce((s,z,j)=>s+z*v[j],0),q));}
   return {p,T,q,n,x,r};
 });
 const b=A.reduce((x,r)=>x*r.q,1);
 if(b*dy>2e7||L>2e7)return [S,L,dy,b,"large"];
 const raw=new Uint8Array(b*dy),regular=new Uint8Array(b*dy);
 for(let a=0;a<L;a++){
   let w=1,t=(a%dy)*b,ok=true;
   for(const R of A){t+=R.x[a%R.n]*w;w*=R.q;ok=ok&&R.r[a%R.T];}
   raw[t]=1;if(ok)regular[t]=1;
 }
 const counts=(v)=>Array.from({length:dy},(_,i)=>v.subarray(i*b,(i+1)*b).reduce((x,y)=>x+y,0));
 const missing=v=>{for(let i=0;i<v.length;i++)if(!v[i]){let j=i%b;return [Math.floor(i/b),...A.map(r=>{let u=j%r.q;j=(j-u)/r.q;return u;})]};return null;};
 return {S,L,dy,moduli:A.map(a=>a.q),b,raw:counts(raw),reg:counts(regular),missingRaw:missing(raw),missingRegular:missing(regular)};
}
for (const [ps,n,L] of [[[5,17],85,41760],[[5,19],95,15240],[[17,19],323,5303520],
                         [[3,5,11],495,95160],[[3,5,19],855,198120]]) {
  const x=calc(ps);
  if(x.L!==L || x.b!==n || Math.min(...x.reg)!==n)throw Error(ps);
}
const coarse=calc([3,13],{3:9,13:13}), fine=calc([3,13],{3:3,13:169});
if(Math.min(...coarse.reg)!==117 || String(fine.missingRaw)!=="0,2,48")throw Error("13");
const ht=(j,m)=>mat(pow(j,m),[[1],[0],[4],[1]],m)[0][0];
if(ht(32,64)!==49||ht(8,16)!==1)throw Error("dyadic labels");
const req={5:1,17:15,19:2}, projections={};
for(const p of [5,17,19]){
  const T=P[p], g=gcd(32,T), out=new Set();
  if(JSON.stringify(pow(T,p))!==JSON.stringify(I))throw Error("period");
  let v=[1,0,4,1];
  for(let a=0;a<T;a++){
    if(a%g===0 && v[0]===req[p])out.add(p===5?""+a%5:p===19?""+a%3:[a%5,a%3].join(","));
    v=K.map(w=>mod(w.reduce((s,x,j)=>s+x*v[j],0),p));
  }
  projections[p]=[...out].sort().join("|");
}
if(projections[5]!=="0"||projections[19]!=="1|2"||
   projections[17]!=="0,0|1,0|1,1|1,2|2,0|2,1|2,2|3,0|3,1|3,2|4,0|4,1|4,2")throw Error("triple");
```

Further question: determine minimal incomplete banks after projecting to the shared addresses, as opposed to classifying primes one by one. The example here rules out characterizing complete banks by a graph of pairwise compatibility.
