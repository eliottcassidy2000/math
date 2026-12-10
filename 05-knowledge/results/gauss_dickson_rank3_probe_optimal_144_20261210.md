# Thirteen projective Frobenius probes: sharp local width 144

This extends [Fermat's width-24 bank for two cubic characters](https://github.com/eliottcassidy2000/math/commit/89ed79b6b02bc984242f4209deffb52e6285292c) to the cubic characters of conductors **7, 13, and 19**. To read all 13 directions of \(\mathbb P^2(\mathbb F_3)\) using prime probes \(q>3\) with \(q\equiv2\bmod3\), a window must have width **at least 144**. This bound is a local obstruction with an exact residue replay. An admissible bank has this width, so its realization by primes is **conditional on Dickson**; no individual all-prime bank of width 144 is claimed here.

## The extra obstruction is a small prime, not a lost character

Use discrete-log generators 3, 2, 2 for 7, 13, 19 respectively, and reduce the logs modulo 3. Normalize a nonzero triple by making its first nonzero component equal to one. Each possible probe is \(q=6k+5\). The resulting projective label sequence has period \(7\cdot13\cdot19=1729\) in \(k\); primes dividing the conductors cannot be probes, and zero rows do not count.

In this first periodic alphabet, the smallest complete window has width **126**, with exactly two cyclic starts modulo 1729. But no such bank can avoid a prime-5 obstruction on every occurrence. If all probes exceed 13, also exclude values divisible by 5 and 11. These are the only extra primes at most 13 not already accounted for by the 6-spaced rail and the conductor exclusions. The period becomes \(95095=5\cdot7\cdot11\cdot13\cdot19\) in \(k\). The exact scan there gives width 144, and the same width already holds when excluding 5 alone. For probes including 5 or 11 themselves, a direct check up to 154 shows only ten directions in either possible shorter window. This establishes the lower bound for all allowed primes, not only those above 13.

## The two starts and one reflected pattern

The full admissibility period has precisely two width-144 starts, \(k=19838,43533\), i.e. \(q=119033,261203\bmod570570\). They are reflections under \(q\mapsto380380-q\), which preserves the rail and the projective labels because its shift is zero modulo every odd conductor or extra filtering prime.

At the first start the available offsets are
\[
0,6,18,24,36,48,54,66,84,90,96,120,126,144.
\]
Only 54 and 84 have the same label; deleting either gives the 13 directions. The **whole 14-offset list** is itself an admissible family on \(570570n+119033\). Primes dividing the coefficient are excluded at every offset. All primes not dividing the coefficient are larger than 14, so they cannot see every residue among the 14 forms. Hence one application of Dickson would give both optimal 13-probe choices in the same window infinitely often.

The two 13-probe choices also have the same tuple singular series: for primes dividing the coefficient, every offset is a unit. Outside that coefficient, only 17 or 23 can divide an offset difference, since all differences are multiples of six of magnitude at most 144. At these two primes the respective counts of occupied residue classes are 11 and 12 for either choice. For all other primes the local factors coincide directly. This is an equality of local obstruction factors, not a prime-count asymptotic.

## Exact periodic replay

A two-pointer scan of a periodic word finds the shortest window containing all 13 labels; keep only starts in the first period while allowing the interval to wrap. The replay checks each period, the duplicate label in the admissible window, the reflection, and the exceptional small primes.
```js
function solve(ps,avoid){
 const P=[...ps,...avoid].reduce((a,b)=>a*b,1);
 const G={7:3,13:2,19:2,31:3};const logs=ps.map(p=>{let x=1,t=Array(p).fill(-1);for(let i=0;i<p-1;i++){if(t[x]!==-1)throw Error("generator");t[x]=i%3;x=x*G[p]%p}return t;});
 const C=Array.from({length:P},(_,k)=>{
  const q=6*k+5;if(avoid.some(p=>q%p===0))return -1;
  const v=logs.map((t,i)=>t[q%ps[i]]);const a=v.find(x=>x!==0);
  return a===undefined||v.includes(-1)?-1:v.reduce((s,x)=>s*3+(a*x)%3,0);
 });
 const target=(3**ps.length-1)/2, cnt=Array(3**ps.length).fill(0);let used=0,best=P,options=[],i=0;
 for(let j=0;j<2*P;j++){
   const w=C[j%P];if(w>=0&&cnt[w]++===0)used++;
   while(used===target&&i<P){
    if(j-i<best){best=j-i;options=[];}
    if(j-i===best)options.push(i);
    const v=C[i++%P];if(v>=0&&--cnt[v]===0)used--;
   }
 }
 return {ps,avoid,P,best,gap:6*best,options:options.length,starts:options.slice(0,25),example:options.length?Array.from({length:best+1},(_,o)=>[6*(options[0]+o)+5,C[(options[0]+o)%P]]).filter(e=>e[1]>=0):[]};
}
const no=solve([7,13,19],[]),five=solve([7,13,19],[5]),both=solve([7,13,19],[5,11]);
if(no.gap!==126||String(no.starts)!=="1396,1463")throw Error(no);
if(five.gap!==144||String(five.starts)!=="308,2548")throw Error(five);
if(both.gap!==144||String(both.starts)!=="19838,43533")throw Error(both);
const F=both.example.map(([q])=>q-119033);
if(String(F)!=="0,6,18,24,36,48,54,66,84,90,96,120,126,144")throw Error(F);
const repeated=both.example.filter(([q,k],i,a)=>a.some(([r,l])=>r!==q&&l===k)).map(([q])=>q-119033);
if(String(repeated)!=="54,84"||380380-(119033+144)!==261203)throw Error(repeated);
for(const p of [17,23])for(const j of [54,84]){
 const z=new Set(F.filter(x=>x!==j).map(x=>x%p)).size;
 if(z!==(p===17?11:12))throw Error([p,j,z]);
}
const logs=[7,13,19].map((p,i)=>{let x=1,a=[];for(let j=0;j<p-1;j++){a[x]=j%3;x=x*[3,2,2][i]%p;}return a});
function l(q){const a=logs.map((x,i)=>x[q%[7,13,19][i]]);if(a.includes(undefined))return null;const t=a.find(s=>s!==0);return t===undefined?null:a.map(x=>(x*t)%3).join('');}
function prime(x){for(let p=2;p*p<=x;p++)if(x%p===0)return false;return x>1;}
for(const q0 of [5,11]){
 const vals=Array.from({length:144},(_,i)=>q0+i).filter(q=>q%6===5&&prime(q)).map(l).filter(x=>x!==null);
 if(new Set(vals).size!==10)throw Error([q0,vals]);
}
console.log("periods 1729, 8645, 95095; exact admissible width 144");
```
