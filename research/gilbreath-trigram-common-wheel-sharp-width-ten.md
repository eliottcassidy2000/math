# Ten is the sharp all-wheel width for a directed-trigram alias

For positive half-gap words, keep the directed trigram multiset and pin both three-letter ends. A leading-one failure-depth alias can first occur at width eight in the [synthetic model](https://github.com/eliottcassidy2000/math/blob/07751e81d5f1768fc900ab22d63df4e72b8d505d/research/gilbreath-directed-k-gram-sharp-synthetic-blind-width.md). **Requiring prime-wheel admissibility raises the sharp width to ten.** Below ten, mod 3 and 5 alone rule out the alias for consecutive odd primes above 5. At ten, the union of the offsets can be admissible for every prime, improving the [width-eleven common-wheel construction](https://github.com/eliottcassidy2000/math/blob/07537d57e0212366d3b74de95970f5d6ea633a47/research/littlewood-gilbreath-trigram-alias-common-all-prime-wheel.md). This is a sharp wheel statement, not an unconditional pair of consecutive-prime windows.

## Why widths eight and nine are impossible

If the first three gaps already fail at a depth up to two, pinning them forces the same first failure. Otherwise the initial tape satisfies a_0=1 and |a_1−1|=1. Positivity requires a_1=2. At depth two the equation is |1−|a_2−2||=1, so a_2 is 2 or 4. The prefix (1,2,2) covers all prime positions modulo 3; hence both tapes must begin (1,2,4).

A directed trigram inventory plus its first two letters gives the entire letter multiset, by counting the final letter of each trigram. Thus with both ends pinned the unpinned middle of the second word must permute the corresponding middle of the first. Through width seven this determines the entire word. At widths eight and nine, enumerate equality patterns with the three specified initial letters distinct. Give a newly encountered letter the next unused label. Enumerate every distinct permutation of the middle and keep the ones preserving the trigram multiset. No bound on the actual gaps is used: the admissibility step assigns each other letter each possible residue independently, using 1,2,4 for the three named letters. This separates necessary prime-wheel tests from bounds on gaps.

There are eight **ordered** equality-pattern pairs at width eight and 156 at width nine. Modulo 3 eliminates all eight at width eight. Twelve survive at width nine, and modulo 5 eliminates all twelve, even when the two words may use different start residues. The enumeration in the replay is an exact finite proof for unbounded gap values.

## Width ten, with one common phase

Use these two words, whose total prime span is 176:
```
A = (1,2,4,33,2,4,6,33,2,1)
B = (1,2,4,6,33,2,4,33,2,1)
```
They have the same first and last three gaps and the same eight directed trigrams. The leading sequences are (1,1,1,26,1,1,1,1,1,0) and (1,1,1,1,24,20,20,1,1,0). The first failures are 3 and 4 (input depth zero). Their union contains thirteen prime offsets. An allowed common starting residue at primes 2,3,5,7,11,13 is respectively 1,2,2,3,1,1; larger primes exceed the number of offsets. The 33 here is a gap value, not a group order or a prime.

The tuple conjecture of Dickson would give infinitely many consecutive-prime realizations at a fixed separation: translate the second word by a fixed H>176 divisible by every prime up to 22. At these primes the union after translation has the same allowed residue, and larger primes cannot be obstructed by at most 22 prescribed primes. Assign a fresh bigger prime to force each omitted odd offset inside either window composite, retaining nonzero residues at all prescribed prime offsets. CRT imposes those choices on the initial parameter. The expected prime forms on the resulting progression remain admissible, and Dickson supplies the two windows. We have not proved Dickson or found an unconditional witness.

## Exact replay

```js
function scan(W){
const A=[0,1,2];function g(a){return a.slice(2).map((v,i)=>a.slice(i,i+3).join(":")).sort().join(",");}
const o=[];
function fill(max){
 if(A.length<W){for(let i=0;i<=max+1;i++){A.push(i);fill(Math.max(max,i));A.pop();}return;}
 const a=A.slice(),b=a.slice(),M=a.slice(3,-3),G=g(a);function perm(i){
  if(i===M.length){if(a.join()!==b.join()&&g(b)===G)o.push([a,b.slice(),max]);return;}
  let used=new Set;for(let j=i;j<M.length;j++)if(!used.has(M[j])){used.add(M[j]);[M[i],M[j]]=[M[j],M[i]];b[3+i]=M[i];perm(i+1);[M[i],M[j]]=[M[j],M[i]];}
 }perm(0);
}fill(2);return o;}
function admiss(a,b,k,p){const r=[1%p,2%p,4%p], out=[];function ok(w){let z=0,M=1;for(let i of w){z=(z+2*r[i])%p;M|=1<<z;}return M!==(1<<p)-1;}
 function walk(){if(r.length>k){if(ok(a)&&ok(b))out.push(r.slice());return;}for(let j=0;j<p;j++){r.push(j);walk();r.pop();}}walk();return out;}

for(const [W,n,n3] of [[8,8,0],[9,156,12]]){
 const a=scan(W), b=a.filter(t=>admiss(...t,3).length);
 if(a.length!==n||b.length!==n3||b.some(t=>admiss(...t,5).length))throw Error(W);
}
const A=[1,2,4,33,2,4,6,33,2,1],B=[1,2,4,6,33,2,4,33,2,1];
function offsets(w){const O=[0];for(const g of w)O.push(O.at(-1)+2*g);return O;}
function head(v){v=v.slice();const H=[];for(let n=v.length;n;--n){H.push(v[0]);for(let i=0;i<n-1;i++)v[i]=Math.abs(v[i]-v[i+1]);}return H;}
const grams=w=>w.slice(2).map((_,i)=>w.slice(i,i+3).join(":")).sort().join(",");
if(grams(A)!==grams(B)||A.slice(-3).join()!==B.slice(-3).join()||
head(A).findIndex(t=>t!==1)!==3||head(B).findIndex(t=>t!==1)!==4)throw Error("tapes");
const U=[...new Set([...offsets(A),...offsets(B)])];
if(U.length!==13)throw Error("union");
for(const [p,b] of [[2,1],[3,2],[5,2],[7,3],[11,1],[13,1]])
 if(U.some(t=>(t+b)%p===0))throw Error("wheel "+p);
```
The directed de Bruijn inventory preserves arrows, not a traversal order. The wheel argument shows exactly how far primality's first local constraints repair that defect in this small case.
