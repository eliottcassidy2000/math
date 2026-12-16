# Sharp safe-band fragmentation despite a previously safe wall

Following the [uncapped prime-wall audit](https://github.com/eliottcassidy2000/math/blob/80973b4cf8ce0b11442a9ec2c939cbeedae85dae/research/gilbreath-cutoff-collar-antidiagonal-prime-audit.md) and the [permanent-hole lemma](https://github.com/eliottcassidy2000/math/blob/244f9a53000ee9ef17277e7153e058ac3443d909/research/ramanujan-gilbreath-cutoff-holes-never-heal.md), here is the sharp count with the additional promise of a previously safe wall.

For a width-w half-height tape (w≥3) whose entire old left edge is binary, the set of nonnegative next inputs keeping the next apex binary has at most **2^(w−3)** integer interval components. This is attained on positive tapes, with positive safe inputs. Start at [0,1], and take inverse folds in order along the old right edge c_0,…,c_(w−1), from apex to last input. Since c_0≤1 the first inverse is [0,1+c_0]. The preceding row's first element is at most 1 and differs from c_1 by c_0, so the second inverse is still initial. The third inverse of an initial interval is always a single interval (possibly not initial). Each later fold at most doubles the count.

For equality use half-gaps **1,2,4,…,2^(w−2),2^(w−1)−1**. Each difference row has the same form shortened by one, so the old left edge is 1,…,1,0. The old right edge read from apex outward is c_j=2^j−1. After the first three folds the band is [1,5]. At each j≥3, the previous maximum is 1+sum_(i<j)c_i=2^j−j<c_j. Both reflected copies stay above zero and are separated by the excluded center c_j, so the count doubles at every fold. Each component has five integers. The endpoints of the entire set are w−2 and 2^w−w. This complements the [compact rank summary](https://github.com/eliottcassidy2000/math/blob/f622fe0148d454f2d70dc8f72bf578144eea4faf/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md): a literal list can be exponentially large even after certifying every preceding update. With a previous half-gap cap B the safe set instead lies in [0,1+wB], so a previous polynomial cap rules out that exponential worst case.

## Prime endpoint wheel and two genuine grafts

The offsets are 2(2^j−1) for 0≤j<w, then 2^(w+1)−4. Modulo any odd prime p the initial offsets omit −2. The final one can fill that missing residue only when 2^w≡1 mod p. Covering every residue would additionally require the initial powers to visit every nonzero residue, so 2 must have order p−1. Thus odd w always gives admissibility, including at p=2 since every offset is even. Even w≥4 fails mod 3. This is the same powers-of-two endpoint geometry as the old Fermat-prime thread, with a different last point; admissibility does not require any further Fermat primes.

For fixed odd w, give each unmarked interior position a separate prime exceeding the span and force the start to be its negative residue at that prime. None of the marked forms vanishes at these covering primes; at other primes the progression is an invertible affine change. Thus the prime-tuples conjecture would give infinitely many consecutive-prime grafts at each fixed odd w, but it is not needed for width five. I checked all starts below five million whose next endpoint in the test is also below the bound: the width-five tape occurs consecutively at starts **704447** and **4849277**. In either case the full band for the next half-gap is **[3,7] ∪ [9,13] ∪ [17,21] ∪ [23,27]**. The actual next primes after the six endpoints are 704521 and 4849349 (half-gaps 7 and 6, both safe). These are real consecutive-prime grafts, not tests at the wall anchored at 2.

```js
function solve(w){
 const t=Array.from({length:w},(_,j)=>2**j-(j===w-1?1:0));
 const rows=[t];while(rows.at(-1).length>1){const a=rows.at(-1);rows.push(a.slice(1).map((x,i)=>Math.abs(x-a[i])));}
 if(rows.some(a=>a[0]>1))throw "old wall";
 const C=rows.map(a=>a.at(-1)).reverse();
 if(C.some((x,j)=>x!==2**j-1))throw "companions";
 let S=[[0,1]];
 for(const c of C){
   const J=[];for(const [l,h] of S){J.push([c+l,c+h]);if(c>=l)J.push([Math.max(0,c-h),c-l]);}
   J.sort((a,b)=>a[0]-b[0]);S=[];
   for(const [l,h] of J){const last=S.at(-1);if(last&&l<=last[1]+1)last[1]=Math.max(h,last[1]);else S.push([l,h]);}
 }
 if(S.length!==2**(w-3)||S.some(([l,h])=>h-l!==4)||S[0][0]!==w-2||S.at(-1)[1]!==2**w-w)throw "profile";
 if(w===5&&JSON.stringify(S)!=="[[3,7],[9,13],[17,21],[23,27]]")throw "width5";
 const E=[0];for(const x of t)E.push(E.at(-1)+2*x);
 for(let p=2;p<=E.length;p++){
  if(Array.from({length:p-2},(_,i)=>i+2).some(i=>p%i===0))continue;
  if(w%2 && new Set(E.map(x=>x%p)).size===p)throw "odd wheel";
 }
 if(w%2===0&&new Set(E.map(x=>x%3)).size!==3)throw "even wheel";
}
for(let w=3;w<=18;w++)solve(w);
const N=5000000,S=new Uint8Array(N);for(let i=2;i*i<N;i++)if(!S[i])for(let j=i*i;j<N;j+=i)S[j]=1;
const E=[0,2,6,14,30,60],hit=[];
for(let p=3;p+60<N;p+=2){
 if(!E.every(j=>!S[p+j]))continue;
 if(Array.from({length:30},(_,k)=>2*k).some(j=>!E.includes(j)&&!S[p+j]))continue;
 let q=p+62;while(q<N&&S[q])q+=2;hit.push([p,q]);
}
if(JSON.stringify(hit)!=="[[704447,704521],[4849277,4849349]]")throw "prime census";
```
