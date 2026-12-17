# Guard coverage of the 42 cap-ten fold-39 extremizers

The [42 normalized tapes](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) need not be equally likely to have a complete composite certificate. For a fixed odd-prime cutoff z, choose uniformly among residue classes surviving the marked offsets. Ask whether the same primes hit every intermediate unmarked offset. This conditional fraction is not the probability of prime occurrence.

Among the 42, there is one best tape up to reversal for *every* cutoff z≥97, including arbitrarily large cutoffs. There are two reversal pairs tied at the first nonzero cutoff 47; the eventual best pair loses to the other pair from 61 through 89 and takes the lead at 97. At cutoff 997 the winner certifies about 24.28289517% of its surviving phases. The other half-span-189 pair certifies about 24.07335208%, and the two half-span-193 all-one tapes each certify about 10.51839088%. These are different reads from minimum guard count: all six of those tapes need four additional guards in the [minimum-count census](https://github.com/eliottcassidy2000/math/blob/c4479baab812cd066ba9685a854276f3af92110d/research/gilbreath-fold39-cap-ten-extremizers-no-occurrence-below-1e21.md).

The two representatives, lexicographically smaller under reversal, are

    eventual winner     2432333133534231515135432334335432345312435124324515312451543
    early lone winner   2432333133534213515135432334335432345312435124324515312451543

## Joint blocking and a cutoff-independent comparison

Each tape has a set A of 62 marked half-coordinates. Use U for the residual omitted sites after crediting forced primes through 61, as in the minimum-count census. Let nu_p(B) count the residues hit by a finite set B. Conditional on A surviving, the chance that a subset B of U all remains *unblocked* is exactly

    product_{3<=p<=z, p prime} (p-nu_p(A union B))/(p-nu_p(A)).

Indeed the blocked position corresponds to a single hole chosen uniformly from the available holes, independently for each p by CRT. For z≥41 all forced primes have already been applied (41 is the largest forced prime in the catalogue). For earlier cutoffs, a success would also have to block every site of U, and the same computation gives zero already on U.

If K is the number still unblocked in U, summing the above formula over the j-subsets B gives E binom(K,j). This recovers the full mass function of K by binomial inversion, not just the expected number. The mass at zero gives the finite-cutoff ranking by exact rational comparison.

At cutoff 193 (the largest half-span), the winning pair has a stochastically smaller K than *every* other tape: its cumulative masses P(K≤k) dominate at each k. Its distribution at K=0,1,2,3,4 is approximately (0.117374,0.361230,0.365330,0.139854,0.016213). The inequalities use exact integer products in the replay.

Every subsequent prime p has no residue collision within the whole support. Among its p−62 available holes, exactly K hit a still-unblocked site, and each of those hits exactly one. Thus the shared transition is K→K−1 with probability K/(p−62), and stays put otherwise. It preserves stochastic order: start two chains with states ordered and use one uniform random number for their decrement events. Adjacent states cannot cross, and equal states move identically. Moreover, for any finite extra set of primes the completion probability from zero is 1 while the completion probability from one is strictly less than 1, since all of those primes can miss that site. The strict CDF advantage at zero over every tape not in the winning pair therefore survives. This closes the ranking at *all* higher cutoffs without sampling any long cutoff sequence.

This separates three tests: whether a palette of sites and labels fits, whether a minimum cover exists, and how large the space of covers is when residue reads are random. A dense guard certificate does not turn a surviving phase into a prime tuple; the finite exclusion through 10^21 remains in force.

## Exact replay

Append to the linked 42-shape replay.

```js
const ps=[];for(let p=3;p<=997;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const nu=(A,p)=>new Set(A.map(x=>x%p)).size;
const choose=(n,k)=>{let v=1n;for(let i=0;i<k;i++)v=v*BigInt(n-i)/BigInt(i+1);return v;};
const pop=m=>{let s=0;while(m){s++;m&=m-1;}return s;};
const A=good.yes.map(({word})=>{
  const a=[0];for(const c of word)a.push(a.at(-1)+Number(c));
  const forced=ps.filter(p=>p<=61&&nu(a,p)===p-1).map(p=>{
    const S=new Set(a.map(x=>x%p));return [p,Array.from({length:p},(_,i)=>i).find(i=>!S.has(i))];
  });
  if(forced.some(([p])=>p>41))throw Error("late forced prime");
  const S=new Set(a), U=Array.from({length:a.at(-1)},(_,i)=>i).filter(i=>!S.has(i)&&
    !forced.some(([p,h])=>i%p===h));
  const B=Array.from({length:1<<U.length},(_,m)=>a.concat(U.filter((_,i)=>m>>i&1)));
  return {word,B,V:B.map(()=>1n),u:U.length};
});
const num=o=>o.V.reduce((v,x,i)=>v+(pop(i)%2?-x:x),0n);
function cmp(a,b){const v=num(a)*b.V[0]-num(b)*a.V[0];return v>0n?1:v<0n?-1:0;}
function mass(o){
  const c=Array(o.u+1).fill(0n);
  o.V.forEach((x,i)=>c[pop(i)]+=x);
  return c.map((_,i)=>c.slice(i).reduce((s,x,k)=>s+(k%2?-1n:1n)*choose(i+k,i)*x,0n));
}
const first="2432333133534213515135432334335432345312435124324515312451543";
const last ="2432333133534231515135432334335432345312435124324515312451543";
const pair=w=>[w,[...w].reverse().join("")].sort().join(",");
let lastLeaders=null, changes=[];
for(const p of ps){
  for(const o of A)o.B.forEach((b,i)=>o.V[i]*=BigInt(p-nu(b,p)));
  const sorted=A.slice().sort(cmp), best=sorted.at(-1);
  const leaders=A.filter(o=>cmp(o,best)===0).map(o=>o.word).sort().join(",");
  if(leaders!==lastLeaders){changes.push(p);lastLeaders=leaders;}
  if(p===61&&leaders!==pair(first))throw Error("early winner");
  if(p>=97&&leaders!==pair(last))throw Error("late winner");
  if(p===193){
    const a=mass(best), c=(v,k)=>v.slice(0,k+1).reduce((s,x)=>s+x,0n);
    for(const o of A){
      const b=mass(o);
      for(let k=0;k<=6;k++)if(c(a,k)*o.V[0]<c(b,k)*best.V[0])
        throw Error("CDF comparison");
    }
  }
  if(p===997&&num(best)*10n**12n/best.V[0]!==242828951701n)throw Error("coverage");
}
if(changes.join()!=="3,47,61,97")throw Error("switch census");
```
