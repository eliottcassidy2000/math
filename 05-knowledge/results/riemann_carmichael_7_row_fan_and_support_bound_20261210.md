# Grade-one Carmichael switches with bounded 7-valuation or bounded support

Let D be the odd part of a totient and m any odd preimage of D at the lowest occupied power-of-two grade (that is, φ(m)=2^a D and a is minimal). There is an odd m' with φ(m')=2φ(m) if **any** of these holds:

- v₃(D)≤17,245;
- v₇(D)≤8,192, *with no bound on v₃(D)*;
- D has at most 17,145 distinct prime factors, *with no bound on any of their multiplicities*;
- both v₁₃(D)≤8,226 and v₁₉(D)≤8,265.

In each case the statement applies to every minimum m. This strengthens the [earlier v₃≤4098 guarantee](https://github.com/eliottcassidy2000/math/commit/9eb9e33cba7bcc3954de8e9122d9e22f2e27e738), and provides independent bounded-row and bounded-support criteria. It is still a finite cascade certificate, not the unrestricted conjecture.

## Why targeting one parent works

If no grade-one move exists, the earlier seed argument forces squared prime factors 3 and 7. If v₃(m)=2 it also forces 13 squared; if v₃(m)≥3 it forces 19 squared. Write s for that branch seed. For a set B of distinct previously forced squared parents different from 3, take a certified prime p=1+d·∏B, where d=6, or also d=18 in the high-3 branch. If p is absent from m, insert p, divide by one factor of every prime in B and by 3 or 9 according to d. All those prime supports remain present, and the totient ratio is exactly 2. If p is present to exponent one, removing it and restoring these odd predecessor factors gives ratio 1/2, contrary to minimality. Thus p too is forced and squared if neither move occurs.

First build a bank of about 1,024 possible parents by the previous recursive method. Then target two fans rather than counting just the total children: require parent 7 in the first fan and parent s in the second. Every child in such a fan spends one copy of the compulsory parent from the odd part D through p−1. In *either* fan the child is also squared, so its own prime appears in the support of D. Children are distinct across the initial bank and both fans, even when their predecessor contains both compulsory parents. All rows below are final counts over the union.

| Branch of the putative obstruction | Distinct children | v₃(D) at least | v₇(D) at least | v_s(D) at least | Distinct prime factors of D at least |
|---|---:|---:|---:|---:|---:|
| v₃(m)=2, s=13 | 17,243 | 17,246 | 8,193 | 8,227 | 17,246 |
| v₃(m)≥3, s=19 | 17,143 | 25,785 | 8,198 | 8,266 | 17,146 |

The three squared seeds themselves are included in the support bounds. Their baseline contributions are 3 or 5 to v₃(D), and one each to v₇(D) and v_s(D). Each child contributes v₃(d) to the 3-row, independently of all other children. The table says more than the displayed disjunction: all inequalities in the appropriate branch must hold for a grade-one obstruction.

## Deterministic exact replay

Every accepted candidate has a Lucas witness with the exhibited complete set of prime divisors of p−1. In particular the test never assumes probable primality of a parent. If a proposal is rejected it need not be shown composite. Initial seed primality is immediate. The codes 6 and 18 debit one and two factors of 3 respectively.

~~~js
function mandatoryBank(seed, mult, goal=4096) {
 const mod=(a,e,n)=>{let v=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)v=v*a%n;return v;};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const lucas=(n,F)=>{
   for(const p of [5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n])if(n!==p&&n%p===0n)return false;
   for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n]){
      if(mod(a,n-1n,n)!==1n)return false;
      if(F.every(p=>gcd(mod(a,(n-1n)/p,n)-1n,n)===1n))return true;
   }
   return false;
 };
 let L=[7n,seed],seen=new Set(L),rows=[];
 function offer(B,base){
   for(const d of mult){let q=B.reduce((s,x)=>s*x,d)+1n;
   if(seen.has(q)||!lucas(q,[2n,3n,...B]))continue;
   seen.add(q);rows.push([q,d,B]);if(base)L.push(q); }
 }
 for(let a=0;a<L.length&&L.length<1024;a++){
  offer([L[a]],true);
  for(let b=0;b<a&&L.length<1024;b++){
   offer([L[a],L[b]],true);
   for(let c=0;c<b&&L.length<1024;c++)offer([L[a],L[b],L[c]],true);
  }
 }
 let v7=1+rows.filter(row=>row[2].includes(7n)).length, vSeed=1+rows.filter(row=>row[2].includes(seed)).length, base=L.length;
 for(let a=1;a<L.length&&v7<goal+1;a++)for(let b=1;b<a&&v7<goal+1;b++){
   let before=rows.length;offer([7n,L[a],L[b]],false);v7+=rows.length-before;
 }
 for(let a=0;a<L.length&&vSeed<goal+1;a++)for(let b=0;b<a&&vSeed<goal+1;b++){
   if(a===1||b===1)continue;
   let before=rows.length;offer([seed,L[a],L[b]],false);
   for(let i=before;i<rows.length;i++){vSeed++;if(rows[i][2].includes(7n))v7++;}
 }
 // Previously certified 7-branch rows may also add to vSeed, which is optional slack.
 const init3=seed===13n?3:5;
 const v3=init3+rows.reduce((a,row)=>a+(row[1]===6n?1:2),0);
 const val=(p)=>1+rows.filter(row=>row[2].includes(p)).length;
 return {seed:String(seed),base,v3,v7:val(7n),vSeed:val(seed),rows:rows.length};
}
const lo=mandatoryBank(13n,[6n],8192);
const hi=mandatoryBank(19n,[6n,18n],8192);
for(const [r,c,a,b,s] of [
    [lo,17243,17246,8193,8227], [hi,17143,25785,8198,8266]]) {
  if(r.rows!==c||r.v3!==a||r.v7!==b||r.vSeed!==s)
    throw Error("certificate mismatch");
}
~~~
