# Two reflected cap-four Euler optima, neither realized through 10^19

[Littlewood's finite-wheel bound](https://github.com/eliottcassidy2000/math/blob/cb74ea20d63284773170266ae5e3d02e30003ea1/research/littlewood-gilbreath-cap-four-prime-euler-wheel-obstruction.md) caps the 32 named Euler labels at 26 for any block of 40 consecutive odd primes with all gaps at most eight. Compressing to translation classes gives the exact local optima and lowers the actual-prime ceiling to **25 for starts at most 10^19**. That is an exclusion, not an attained actual-prime record.

Modulo 210 there is just one eligible run of wheel units per period. It starts at 11, ends at 199, and has 46 units. Increasing 40-point subsequences with steps at most eight give 215,914 candidates before normalizing translation. A pattern survives a new prime p precisely when its 40 offsets do not cover all residues mod p; CRT makes the surviving start phases at distinct primes independent. For p>40 noncoverage is automatic. For p=11,13,17,19 the first-failure counts are 213194,2322,34,260; the remaining 104 normalized patterns survive *all* local tests. Their score histogram from 17 up through 26 is (2,4,2,6,10,26,22,20,10,2).

The two patterns scoring 26 are reflections across the diameter 188. The first has offsets
```
0,2,6,8,12,20,26,32,36,42,48,50,56,60,68,72,78,86,90,92,
98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,182,186,188.
```
Only six offsets per pattern differ; the overlap has 34 sites. Each has 160 compatible phases modulo 41#=304250263527210, with least starts 1269754780991 and 3998360251001 respectively. Replaying those progressions through 10^19 yields 5,258,828 and 5,258,832 starts. All have a composite site; divisors through 193 suffice. The starts at or below 41 were also checked directly, and all have a gap of at least 14 in the required window. Since the least surviving phases are larger than every divisor in the finite replay, no prime-equals-divisor exception is hidden in the progression test.

The exact global statement here is about *admissible prime patterns*, not consecutive-prime existence. The finite replay excludes even nonconsecutive all-prime realizations of the two optimal patterns in the specified height range. It uses no assumption about prime-tuple asymptotics and neither settles the integer Gilbreath wall nor bounds blocks with a gap above eight.

~~~js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const primes=Array.from({length:192},(_,i)=>i+2).filter(prime);
const base=[2,3,5,7], extra=primes.filter(p=>p>7&&p<=40);
const units=Array.from({length:210},(_,i)=>i+1).filter(x=>base.every(p=>x%p));
const cut=units.findIndex((x,i)=>x-(i?units[i-1]:units.at(-1)-210)>8);
const runs=[];
for(let k=0,B=[];k<=units.length;k++){
  let i=(cut+k)%units.length,x=k===units.length?Infinity:units[i]+(cut+k>=units.length?210:0);
  if(B.length&&x-B.at(-1)>8){if(B.length>=40)runs.push(B);B=[]} B.push(x);
}
if(runs.length!==1||runs[0].length!==46||runs[0][0]!==11||runs[0].at(-1)!==199)throw Error("base run");
function score(P){
 const s=new Set();
 for(let i=0;i<32;i++){
   let b=((P[i]^P[i+8])>>1)&1;
   for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){
     b^=((P[i+(r+j)%8]>>1)&1)<<r; if(!j)break;
   }
   s.add(b);
 }
 return s.size;
}
const keep=new Map(), fail={}; let total=0;
function go(B,i,A){
 if(A.length===40){
   total++; const x=A.map(v=>v-A[0]);
   for(const p of extra)if(new Set(x.map(v=>v%p)).size===p){
     fail[p]=(fail[p]??0)+1;return;
   }
   keep.set(x.join(","),score(x));return;
 }
 for(let j=i+1;j<B.length&&B[j]-B[i]<=8&&A.length+B.length-j>=40;j++){
   A.push(B[j]); go(B,j,A); A.pop();
 }
}
for(const B of runs)for(let i=0;i<=B.length-40;i++)go(B,i,[B[i]]);
const hist=Array(10).fill(0);
for(const v of keep.values()){if(v<17||v>26)throw Error("score");hist[v-17]++}
if(total!==215914||Object.values(fail).join()!=="213194,2322,34,260"||
   hist.join()!=="2,4,2,6,10,26,22,20,10,2")throw Error("census");
const winners=[...keep].filter(([k,v])=>v===26).map(([k])=>k.split(",").map(Number));
if(winners[0].map(v=>188-v).reverse().join()!==winners[1].join())throw Error("reflection");
let small=[];for(let p=3;small.length<60;p+=2)if(prime(p))small.push(p);
for(let i=0;small[i]<=41;i++){
 if(Math.max(...small.slice(i+1,i+40).map((q,j)=>q-small[i+j]))<14)throw Error("small");
}
const X=10n**19n, matches=[];
for(const x of winners){
 const bad=p=>new Set(x.map(v=>(p-v%p)%p));
 let M=1n,R=[0n];
 for(const p of primes.filter(p=>p<=41)){
   const badP=bad(p),P=BigInt(p),S=[];
   for(const a of R)for(let k=0;k<p;k++){
     let b=a+BigInt(k)*M;if(!badP.has(Number(b%P)))S.push(b);
   }
   R=S;M*=P;
 }
 if(R.length!==160||M!==304250263527210n||R.some(a=>a<=193n))throw Error("phase");
 const newPrimes=primes.filter(p=>p>41);
 let count=0,last=0,left=0;
 for(const a of R){
   const rows=newPrimes.map(p=>[p,bad(p),Number(M%BigInt(p)),Number(a%BigInt(p))]);
   const stop=Number((X-a)/M);
   for(let k=0;k<=stop;k++){
     count++;let found=false;
     for(const [p,S,step,base] of rows)if(S.has((base+k*step)%p)){
       last=Math.max(last,p);found=true;break;
     }
     if(!found)left++;
   }
 }
 matches.push([count,last,left].join());
}
if(matches.join(";")!=="5258828,193,0;5258832,173,0")throw Error("height replay");
~~~
