# The exterior-gap pair has one hidden comparison, at 233

December 12, 2026. Fix [Erdős's literal 815-site 223# wheel word](https://github.com/eliottcassidy2000/math/commit/350d5b36defbd9cb18b705c1fd42cda82757e93e), with internal offsets H in [0,6908], and keep all phases through 223 fixed. Hadamard observed that both original exterior gaps (28,24) persist. Here is an exact classification of *all* gap pairs that can occur on sufficiently large finite wheels with this fixed core. **There is only one additional joint test after verifying the gaps separately: the two exterior offsets cannot occupy residues 23 and 45 modulo 233 in either order.**

For example the left gap 2074 and the right gap 360 are attainable separately, even with the original opposite gap on the other side. But (2074,360) is impossible at any cutoff including 233: the outside offsets −2074 and 7268 fill the two missing 233 residues. It is the smallest such failure by sum of the gaps.

## Exact arithmetic classification

For positive gaps a,b, let the outside marks be u=−a and v=6908+b. Both must avoid every original forbidden class modulo each prime through 223. For a new prime p, let D_p be the missing residue set of H.

- If |D_p|=1, both marks must avoid that one residue individually. The complete list beyond 223 is (prime, residue):
```
(227,128), (229,154), (239,166), (241,37),
(251,209), (257,245), (269,24).
```
- If |D_p|=2, both marks can be individually legal and jointly illegal. The only such prime is 233, with D_233={23,45}. Reject just the two ordered pairs of distinct missing residues.
- If |D_p|≥3, the marks cannot saturate it. The replay checks every prime through 817, after which H plus two marks is too small to saturate any prime.

This proves necessity. For sufficiency, first choose at each new prime up to 817 an unoccupied residue. Then every unmarked site between the intended neighbors that was not already blocked can be assigned its own fresh prime larger than the whole span, with the residue chosen to kill that site. Such a prime cannot kill any other site of that interval. At other primes up to the largest assigned prime, choose any missed residue. CRT joins the phase choices; after that one can extend to every larger finite cutoff without changing the marked interval. In particular the two exterior sites really are *immediate* neighbors, not just admissible extras. The replay explicitly builds phase lists for (28,360) and (2074,24), with 31 and 203 old-wheel blockers respectively, at convenient nonminimal cutoffs 7561 and 10861. For the forbidden pair, no choice at a later prime can undo saturation at 233.

To verify the first failure, enumerate independently legal positive a,b≤2434, the sum of the displayed pair; all smaller-sum possibilities are inside that box. The replay runs through 5,000 in both coordinates, giving 486 left and 470 right candidates, with ten joint rejections. This is a result about extensions of this one fixed witness, not a census of other maximizing shapes or an actual run of primes. Actual prime realization with prescribed guards remains conditional on the corresponding prime-tuples conjecture.

## Density and a small matrix dictionary

Let F consist of the primes through 223 and the seven listed singleton primes. The single-gap density is δ=∏_(p in F)(1−1/p)=0.10002047997… on either side. The joint density in large square boxes is exactly
```
δ² (1 − 2/233²) = 0.010003727864…
```
by CRT, the extra factor deleting two points from the 233-by-233 residue matrix. That compatibility matrix is the all-ones matrix minus the two nonreflexive entries (23,45) and (45,23). It has rank three (an ordinary row and the two exceptional rows span it), even though every one-coordinate residue is permitted at that prime. The exact dictionary is a marked two-input comparison; it is not an unmarked tournament matrix or an identification with Frobenius.

## Three archive draws

- [Circulant tournament Fourier split](https://github.com/eliottcassidy2000/math/commit/a905075c54a72dd9fe5634a59099967fedb3515c): separate the universal baseline from the small marked correction. Here the two corrected entries are the entire dependence.
- [Unmarked rotational obstruction for runner tightness](https://github.com/eliottcassidy2000/math/commit/ac597387879190110274d80c81e1186842893e6c): single-observer summaries cannot recover which boundary pair was tested. The two endpoint coordinates must be retained before taking a quotient.
- [Balanced binary Smith defects](https://github.com/eliottcassidy2000/math/commit/8adaacef243370e216120b5d1b16e8f6125f111c): equal defect counts can hide different placement. The two missing residues at 233 are not interchangeable with two choices of independent singleton sieves.

## Replay (Node.js)

```js
const B=BigInt("237412889704655986760106497778165833543010334271706080579634696440670529056669895981511"),T=6908;
const P=Array.from({length:816},(_,i)=>i+2).filter(p=>{for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;});
const mod=(x,p)=>(x%p+p)%p;
const old=P.filter(p=>p<=223).map(p=>[p,mod(-Number(B%BigInt(p)),p)]);
const good=(u,L)=>L.every(([p,r])=>mod(u,p)!==r);
const X=Array.from({length:T+1},(_,u)=>u).filter(u=>good(u,old));
const miss=p=>Array.from({length:p},(_,r)=>r).filter(r=>!X.some(u=>u%p===r));
const W=P.filter(p=>p>223).map(p=>[p,miss(p)]);
const singles=W.filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const doubles=W.filter(([p,a])=>a.length===2);
const free=old.concat(singles);
const L=[],R=[];
for(let d=1;d<=5000;d++){
 if(good(-d,free))L.push(d);
 if(good(T+d,free))R.push(d);
}
const fail=(a,b)=>doubles.filter(([p,[u,v]])=>{
 const l=mod(-a,p),r=mod(T+b,p);return l===u&&r===v||l===v&&r===u;
}).map(z=>z[0]);
const pairs=[];
for(const a of L)for(const b of R)if(fail(a,b).length)pairs.push([a,b,fail(a,b)]);
pairs.sort(([a,b],[x,y])=>a+b-x-y||a-x);
const delta=free.reduce((s,[p])=>s*(1-1/p),1);
const factor=doubles.reduce((s,[p])=>s*(1-2/p**2),1);

if(X.length!==815||String([L[0],R[0]])!=="28,24"||singles.length!==7||JSON.stringify(doubles)!=="[[233,[23,45]]]"||String(pairs[0].slice(0,2))!=="2074,360"||pairs.length!==10)throw Error("guard classification");

function place(a,b){
 if(!good(-a,free)||!good(T+b,free)||fail(a,b).length)return null;
 const H=new Set([-a,...X,T+b]), vanish=[];
 for(let u=-a;u<=T+b;u++)if(!H.has(u)&&good(u,old))vanish.push(u);
 const isPrime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
 const A=new Map(old),span=T+a+b;
 for(let p=224,j=0;p<=Math.max(223,span)||j<vanish.length;p++){
  if(!isPrime(p))continue;
  if(p>span&&j<vanish.length){A.set(p,mod(vanish[j++],p));continue;}
  const q=new Set([...H].map(u=>mod(u,p)));
  let k=0;while(q.has(k))k++;
  if(k===p)throw Error("saturation");
  A.set(p,k);
 }
 const out=[];for(let u=-a;u<=T+b;u++)if(good(u,[...A]))out.push(u);
 if(out.length!==817||out.some(u=>!H.has(u)))throw Error("literal guard");
 return {a,b,blockers:vanish.length,constructedCutoff:[...A.keys()].at(-1)};
}
const tests=[place(28,24),place(28,360),place(2074,24),place(2074,360)];
if(tests[0]?.blockers!==0||tests[1]?.blockers!==31||tests[2]?.blockers!==203||tests[3]!==null)throw Error('guard examples');
console.log({singles,doubles,delta,joint:delta**2*factor,nearestFails:pairs.slice(0,8),tests});
```
