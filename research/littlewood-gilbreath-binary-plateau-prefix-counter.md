# Binary plateau exits: the missing phase is a prefix count

The [marked plateau position lift](https://github.com/eliottcassidy2000/abstract-structures/blob/3cbdd95259fdd294ac1e61c6eeb8f92f5d44e643/cards/marked-ray-escape/gilbreath-divisor-plateau-position-lift.md) separates positional ownership from the height of the exterior sibling. Its generic exterior fold can be replaced by one **exact integer counter** on a binary plateau. This is a restricted transfer of the [fixed-depth phase-versus-hull distinction](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md). The reduction is all-depth and does not require bounded-width input boxes.

Let a left-facing base be `(z | h b_0,...,h b_{L-1})`, with nonnegative integer z and each b_j in {0,1}; reverse it for the opposite end. Write
```
A_k = XOR of b_j over j a bit-submask of k,
K_k = sum of A_i over 0 <= i < k.
```
At row k the internal parent nearest the external site is h A_k by Lucas; the exterior parent is F^K_k(z) for F(u)=|u-h|. Indeed the recursion for the external parent composes F when A_i=1 and the identity when A_i=0. The order of those two maps is irrelevant. Write z=qh+r, 0<=r<h. The exact exterior parent is
```
z - k' h                             if k'=K_k < q
r                                    if k'>=q and k'-q even
h-r                                  if k'>=q and k'-q odd.
```
The formula works at r=0, including alternation between 0 and h. If A_k=1 and the named owner is eligible, a paid exit of height at least 2 occurs exactly when the exterior parent w satisfies 1<=w<=h-2; the exit height is h-w. If w=0 the old height persists; if w>=h the internal parent cannot have produced a strictly smaller height by subtraction along its maximal-parent path. In particular, when 0<z<h, only the parity of K_k is needed once the isolated exterior value is known. When z may be high, one must keep the threshold q as well.

All A_k are the binary subset-zeta transform of the base. Run the in-place update A[k] ^= A[k xor 2^j] for each k with bit j set, then take ordinary integer prefix counts. One facing-end table costs O(L log L) bit updates and O(L) integer operations and storage, instead of recomputing O(L²) interior values. Pad by zeros to a power of two or restrict updates to k<L; neither changes the requested outputs. The table gives *all* exit magnitudes, not all named owners. In particular a dyadic shortcut may give the wrong owner: on (1,1,0) the depth-two apex is 1, but the two one-step parents are (0,1), and the actual surviving path leads to the middle 1. The shortcut via endpoints alone points to the first 1. Thus the speedup applies to the magnitude gate, not to named eligibility. If every mark is eligible, the transform and counter give the full one-plateau exit table. If the maximum of the whole current row is less than 2h, every h-divisible run is automatically binary after scaling.

## Thin exterior: one shifted Pascal bit

If 0<z<h, the parity counter itself is another Lucas read. Summing the Pascal coefficients of rows 0 through k−1 gives binom(k,j+1) at site j by the hockey-stick identity. Thus K_k mod 2 is the XOR of b_(s−1) over the **nonzero** submasks s of k. At k=2^m and k<L, this simplifies to A_k=b_0 XOR b_k and K_k mod 2=b_(k−1). The two end bits select the live parent; the penultimate bit decides whether the exit is z or h−z. This is a named three-site test for the magnitude, not for provenance of the live parent.

## A false-hot and false-cold on consecutive primes

* 193, 197, 199, 211, 223 give raw half-gaps (2,1,6,6), then (1 | 5,0). At k=1 the internal parent is 5 and K=1, so the exterior changes from 1 to 4. The proposed exit cools to **1**, not 4.
* 4663, 4673, 4679, 4691, 4703 give (5,3,6,6), then (2 | 3,0). At k=1 the internal parent is 3 and K=1, so the exterior changes from 2 to 1. The exit remains hot at **2**, not 1.

The reflection keeps the exterior residue up to sign and makes the two errors possible in opposite directions. This is not a bound on the run lengths of actual primes and does not prove the leading wall. It is a way to avoid residue-only false joins at binary plateaux.

Replay in JavaScript (full exterior rows compared against the formula, including the higher exterior strip; 712,878 states):
```js
function run(){
let cases=0,jobs=0, ownerMiss=null, holes=null;
for(let h=2;h<=7;h++)for(let n=1;n<=9;n++)for(let m=0;m<1<<n;m++){
 let b=Array.from({length:n},(_,i)=>(m>>i)&1), v=b.slice();
 for(let k=1;k<n;k*=2)for(let j=0;j<n;j++)if(j&k)v[j]^=v[j^k];
 for(let z=0;z<=3*h;z++){
  let row=[z,...b.map(x=>h*x)],K=0;
  for(let k=0;k<n;k++){
   let l=Math.floor(z/h),r=z%h, w=K<l?z-h*K:((K-l)%2?h-r:r);
   if(row[0]!==w||row[1]!==h*v[k])throw Error([h,n,m,z,k,K,row,w,v[k]]);
   if(v[k]&&Math.abs(w-h)!==Math.abs(row[0]-row[1]))throw Error("exit");
   if(h===3&&n===3&&m===5&&z===1&&k===1)holes=[w,h-w];
   K+=v[k];row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));cases++;
  }jobs++;
 }
}
return {jobs,cases,holes}
}
console.log(run());
function prime(x){for(let j=2;j*j<=x;j++)if(x%j===0)return false;return x>=2}
for(const [lo,hi,want,out] of [[193,223,"193,197,199,211,223",1],[4663,4703,"4663,4673,4679,4691,4703",2]]){
 const p=Array.from({length:hi-lo+1},(_,i)=>lo+i).filter(prime);
 if(p.join()!==want)throw Error(p);
 let a=p.slice(1).map((x,i)=>(x-p[i])/2);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==out)throw Error(a);
}
```

## Two-height order: exact swap cost and a prime witness on each side

Let 0<a≤b and F_c(z)=|z-c|. Directly splitting at z=a,b and at the zero in the inner absolute value gives

    F_b(F_a(z)) - F_a(F_b(z)) = 2 max(0,min(z,a,b-a,b-z)).

So putting the smaller toll first never lowers the **two-step** output, with exact equality for z=0 or z≥b (and whenever a=b). No absolute-value continuation can amplify the mismatch, by 1-Lipschitzness. A multiset of tolls plus only a bound on their inversion order thus gives a certified error budget: sum 2 min(a,b-a) over adjacent swaps used to reach the reference ordering. Later folds can reverse the sign, so this is not a global sorting extremum.

The first same-row illustrative pair in the normalized first-difference row is already on consecutive primes:

* 2767, 2777, 2789, 2791, 2797 give raw half-gaps (5,6,1,3), then (1 | 5,2). Its facing tolls are (5,3); the second output is 1.
* 46051, 46061, 46073, 46091, 46093 give (5,6,9,1), then (1 | 3,8). Its facing tolls are (3,5); the second output is 3.

These are the earliest occurrences in that row for each order with z=1, checked by a consecutive-prime sieve through 46093. At row zero the (5,3) order with z=1 is impossible on any four consecutive odd primes starting above 3: the two possible half-gap triples (1,5,2) and (1,5,8) both cover every residue mod 3 in their four partial-sum sites. The opposite order occurs already at 4049, 4051, 4057, 4073. These examples distinguish the *local* normalized cooling cutoff, not the global prime-2 wall.

```js
function find(){
const N=1000000,s=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!s[i])P.push(i);
let row=P.slice(1).map((p,i)=>(p-P[i])/2);
const out={};
for(let d=0;d<=20;d++){
for(let i=0;i<row.length-2;i++){const z=row[i],a=row[i+1],b=Math.abs(a-row[i+2]);if(z!==1||!(a===3&&b===5||a===5&&b===3))continue;
const k=[d,a,b].join();if(!out[k])out[k]={d,z,a,b,value:Math.abs(Math.abs(z-a)-b),primes:P.slice(i,i+d+4)};
}
row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
}
return out;
}
const t=find();
if(t["1,5,3"].primes[0]!==2767||t["1,3,5"].primes[0]!==46051||t["0,5,3"])throw Error("prime replay");
for(let a=1;a<30;a++)for(let b=a;b<30;b++)for(let z=0;z<60;z++){
 const f=(c,x)=>Math.abs(x-c);
 if(f(b,f(a,z))-f(a,f(b,z))!==2*Math.max(0,Math.min(z,a,b-a,b-z)))throw Error("swap");
}
```
