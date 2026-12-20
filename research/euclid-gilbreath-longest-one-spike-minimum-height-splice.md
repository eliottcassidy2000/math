# The longest cap-ten one-spike cone: exact minimum spike and apex

[Shannon's exact 74-gap fence](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) forces both arms of a 149-gap admissible word with one spike to be among its six extremal words. Each has half-span 225. I computed the full second-arm translation sieve for all 36 ordered pairs.

**The minimum exceptional half-gap is 708,856,999,402,712**, attained by exactly two arms, which are reversals of one another as full words. At depth 148 their normalized apex is 2. For the other 34 ordered pairs the apex is 0 for every admissible spike height. Thus maximum-length splicing is not a binary-reset theorem, even though it gives a constant rather than growing apex at this depth. These are admissible windows, not observed consecutive primes.

For the shift X between the first marks of the two arms, H=X−225. The winning CRT class from wheels with exactly one allowed shift is X≡100356472348517 (mod 152125131763605); the first all-wheel admissible shift is X=708856999402937. Every pair has a one-class CRT restriction modulo at least this same modulus. At most five representatives per ordered pair need to be checked up to the winning bound; no scan over trillions of integers is needed.

## Reproducible exact certificate

Order the arm types as the three representatives in Shannon's note followed by their reversals in the same order (index 0 through 5). Use those digit strings as `words` below. The translation test is precisely properness of the union of the two named residue sets at every odd prime ≤149. Primes >149 exceed the 150 marks (the next prime is 151).

```js
const W=words.concat(words.map(w=>[...w].reverse().join("")));
const S=W.map(w=>[...w].reduce((a,c)=>[...a,a.at(-1)+Number(c)],[0]));
const P=Array.from({length:147},(_,i)=>i+3).filter(n=>{
 for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;
});
const bound=708856999402937n, winners=[], exceptional=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let a=0n,m=1n;const checks=[];
 for(const p of P){
  const A=new Set(S[i].map(x=>x%p)), B=new Set(S[j].map(x=>x%p));
  const allowed=Array.from({length:p},(_,r)=>new Set([...A,...[...B].map(x=>(x+r)%p)]).size<p);
  if(allowed.filter(Boolean).length===1){
   const b=BigInt(p),r=BigInt(allowed.indexOf(true));
   while(a%b!==r)a+=m;m*=b;
  }else checks.push([BigInt(p),allowed]);
 }
 if(m<152125131763605n)throw Error("CRT floor");
 for(let x=a<231n?a+m:a;x<=bound;x+=m)
  if(checks.every(([p,v])=>v[Number(x%p)])){
   if(x!==bound)throw Error("smaller winner");
   winners.push([i,j]);}
 // Compute the affine germ at H=+infinity. Every sign is valid past cutoff.
 let row=[...[...W[i]].map(x=>[0,+x]),[1,0],...[...W[j]].map(x=>[0,+x])];
 let cutoff=0;
 while(row.length>1)row=row.slice(1).map(([s,c],k)=>{
    s-=row[k][0];c-=row[k][1];
    if(!s)return [0,Math.abs(c)];
    if(s<0){s=-s;c=-c;}cutoff=Math.max(cutoff,-c);return [s,c];
 });
 if(cutoff>79||row[0][0]||![0,2].includes(row[0][1]))throw Error("apex");
 if(row[0][1]===2)exceptional.push([i,j]);
}
if(JSON.stringify(winners)!=="[[0,4],[1,3]]"||
   JSON.stringify(exceptional)!==JSON.stringify(winners))throw Error("pair list");
```

The affine cutoff is at most 79 half-gap units for every arm pairing. The sieve's enormous lower bound makes the affine calculation exact on the entire admissible splice domain, without sampling the spike height.
