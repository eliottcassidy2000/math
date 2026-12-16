# All fourth-order signs persist on the leading cap-83 row

The [pair and triple census](https://github.com/eliottcassidy2000/math/blob/8bffc9db29804fdfa8b88714e276d6af3a5db855/research/heraclitus_gilbreath_cap83_permanent_pair_and_triple_correlations.md) examines named interaction signs after removing lower-order survival effects. At order four the [same 39 named sites](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) have **21,063 positive forever, 61,188 negative forever** among the 82,251 quadruples, for all cutoffs from 2011. This also holds if any subset of the later primes is used. No fourth-order sign can cross after that cutoff (in contrast to the one third-order crossing).

## Order-k clean-tail transfer

For named set S let J(S) be its joint survivor probability and J(empty)=1. Its order-k log interaction is
```
I(S) = sum_(T⊆S) (−1)^(|S|−|T|) log J(T),   |S|=k .
```
At an active prime q the factor in J(T) is 1−d_q(T)/a_q, where d is the number of distinct legal residues represented by T and a is the total number of legal classes. At a clean prime d_q(T)=|T|, so the same additive correction applies to every S of order k:
```
Δ^k log(1−x/a)|_(x=0)
  = −(k−1)! ∫_[0,1]^k (a−x_1−...−x_k)^(−k) dx .
```
This follows by k uses of the fundamental theorem of calculus. For a>k it is strictly negative, with magnitude between (k−1)!/a^k and (k−1)!/(a−k)^k. For k≥2 it has summable tails as a grows linearly in q. Thus named order-k rankings are exactly preserved after the clean cut, and every sign can cross at most once, downward. This is an interaction on the Boolean lattice of addresses, not the k-th cumulant of the count.

Here k=4, a=q−11, and every later q is coprime to 6. Among each block of six integers starting at 2017+6r there are at most two eligible primes. Thus the entire remaining correction is at most
```
12 sum_(r≥0) (2002+6r)^(−4)
 ≤ 12/2002^4 + 2/(3·2002^3) < 8.4·10^(−11).
```
The closest positive interaction, at {2,132,159,303}, is approximately 1.117·10^(−10) before subtracting the remaining clean tail. A cruder bound using all odd integers does not settle it.

## Integer replay and error certificate

The following uses the Taylor series for −log(1−d/a), retaining the first 14 terms and truncating each term on a 10^18 grid, then truncating on the 10^15 grid. Since d≤4, a≥78, the omitted series has size at most (4/78)^15/[15(1−4/78)]<10^−20. Thus each table entry has absolute error <1.02·10^−15. There are 282 primes and 15 nonempty subsets per quadruple, so the whole error is <4.4·10^−12. Integer sums are guarded by safe-integer checks. The signed extrema on the 10^15 grid are 111608 for the smallest positive and −428540 for the largest negative; subtracting the error and the full tail bound leaves the sign unchanged.

```js
const R=[2,15,20,48,50,63,68,69,102,104,105,117,119,120,123,132,140,147,159,170,183,189,194,198,204,207,209,218,222,224,228,237,257,258,288,294,300,303,308], E=[0,30,62,99,137,167,215,245,275,305,335];
const primes=[];
for(let p=3;p<=2011;p+=2)if(primes.every(q=>p%q))primes.push(p);
const K=10n**18n;
function logfloor(d,a){
  let t=0n;
  for(let j=1n;j<=14n;j++)t+=K*BigInt(d)**j/(j*BigInt(a)**j);
  return -Number(t/1000n);
}
const rows=primes.filter(p=>p>83).map(p=>{
 let e=new Set(E.map(x=>x%p)),a=p-e.size;
 return [R.map(x=>e.has(x%p)?-1:x%p),Array.from({length:5},(_,d)=>logfloor(d,a))];
});
const memo=new Map, pc=x=>x.toString(2).replace(/0/g,"").length;
function total(t){
 let key=t.reduce((s,i)=>s*40+i+1,0);
 if(t.length<4&&memo.has(key))return memo.get(key);
 let z=0;
 for(const [l,w] of rows){
   const v=new Set(t.map(i=>l[i]));v.delete(-1);z+=w[v.size];if(!Number.isSafeInteger(z))throw Error('sum range');
 }
 if(t.length<4)memo.set(key,z);
 return z;
}
let n=0, pos=0, posmin=Infinity, negmax=-Infinity, arg;
for(let a=0;a<39;a++)for(let b=a+1;b<39;b++)
for(let c=b+1;c<39;c++)for(let d=c+1;d<39;d++){
 let t=[a,b,c,d], z=0;
 for(let q=1;q<16;q++){z+= (pc(q)%2?-1:1)*total(t.filter((_,i)=>q>>i&1));if(!Number.isSafeInteger(z))throw Error('exchange range');}
 if(!Number.isSafeInteger(z))throw Error("range");
 n++;if(z>0){pos++;if(z<posmin){posmin=z;arg=t.map(i=>R[i]);}}else negmax=Math.max(negmax,z);
}
console.log(JSON.stringify({n, rounds:rows.length,pos,posmin,negmax,arg}));
if(n!==82251||pos!==21063||posmin<110000||negmax>-110000)throw Error("gap");
```

This extends a named dependence census; it neither factors the full survivor-count law nor gives a statement about actual prime patterns. The [older finite Gilbreath strip](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8) similarly isolates exactly which forcing information persists, but its spatial state and success test are different. Here a count-only observer cannot name which subset carries an interaction.
