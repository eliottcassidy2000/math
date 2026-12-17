# Finding the scale of the 415-root inventory: exact fixed and adaptive reads

In the [sharp split p=23 census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b847f9fb5db2b79f101df31326e857393adf3375/sources/project11-fully-split-wild-determinant-minimum-at-twenty-three.md), the 22 optimal inventories are one dilation orbit, with five holes H={2,11,20,21,22} and one doubled residue 8 in a representative. Assume the unknown inventory is in that orbit, with the origin and residue addresses fixed. A population read at r returns whether the packet population is 0,1,2; a hole-only read merges 1 and 2. These are named root-side observations, not the pooled determinant values that are blind over the base field. They also differ from [recovering arbitrary affine charges](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6f4a3e88aa3224c7f508c50911e85e425f5168c4/sources/project11-finite-log-cauchy-inverse-named-distance.md) at known holes.

For fixed banks the exact size and number of optimal banks depend on the minimum desired distance d (which tolerates u wrong reads and v erasures if d≥2u+v+1):
```
distance       population bank size (count)     hole-only bank size (count)
1              7 (7700)                         8 (2244)
2              9 (154)                         10 (11)
3             11 (2)                           14 (22)
4             15 (418)                         17 (44)
5             17 (22)                          21 (22)
6             21 (22)                          22 (1)
7             22 (1)                           impossible
```
At distance 3, the two optimal population banks are precisely the **quadratic residues and their complement** in F_23^*. In Paley(23) these are the two named neighborhoods of zero. This quadratic structure belongs to the observer, not the optimal five-hole set: imposing a [quadratic coset on the physical holes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f633d2ce94c5994240b90eba0fb2a49749f6fb34/sources/project11-paley-half-support-class-number-and-paired-budget.md) is a different restriction and raises the physical root cost.

In the clean adaptive model the optimal worst-case counts are **five** population reads or **six** hole reads. First-response populations have class sizes 5,16,1 at any r. A remaining depth k of population tests can resolve at most 2^(k+1)−1 candidates, since the doubled branch of any probe has at most one candidate and the other two branches contribute recursively. So four reads cannot resolve the 16-candidate branch. Hole-only first branches have sizes 5 and 17, so five binary reads cannot resolve the 17. Exact decision recursion constructs the two matching upper bounds.

## Integer replay

The bit mask D(u,v) records the residues where two dilations disagree. A physical bank B is valid iff the smallest |B∩D(u,v)| reaches d. To certify minimality it suffices to enumerate all one-smaller banks as validity is upward closed. For the adaptive test, recursively ask each r and intersect the current candidates with each answer fiber; uniform answers can be skipped. A uniform test already made cannot arise as a useful query later.

```js
const R=Array.from({length:22},(_,i)=>i+1),H=[2,11,20,21,22],full=(1<<22)-1;
const obs=(u,r)=>r===8*u%23?2:H.some(h=>r===h*u%23)?0:1;
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
for(const binary of [false,true]){
 const Q=R.map(r=>Array.from({length:binary?2:3},(_,v)=>R.reduce((s,u,i)=>{
  const y=obs(u,r);return s+(((binary?Math.min(y,1):y)===v)<<i);
 },0)));
 const D=[];
 for(let i=0;i<22;i++)for(let j=i+1;j<22;j++)
  D.push(Q.reduce((s,a,k)=>s+((a.find(b=>b>>i&1)!==a.find(b=>b>>j&1))<<k),0));
 const tbl=binary?[[8,2244],[10,11],[14,22],[17,44],[21,22],[22,1],[23,0]]:
  [[7,7700],[9,154],[11,2],[15,418],[17,22],[21,22],[22,1]];
 let qr=0;for(let u=1;u<=11;u++)qr|=1<<((u*u%23)-1);
 function count(d,n){let number=0;
  function f(m,k,s){
   if(!s){if(D.every(x=>pop(m&x)>=d)){
     number++;if(!binary&&d===3&&n===11&&m!==qr&&m!==(full^qr))throw Error("not Paley");
   }return;}
   for(let j=k;j<=22-s;j++)f(m|1<<j,j+1,s-1);
  } f(0,0,n);return number;
 }
 tbl.forEach(([n,c],i)=>{if(count(i+1,n-1)||count(i+1,n)!==c)throw Error([binary,n,c])});
 const seen=new Map();
 function can(s,k){
  if(!(s&(s-1)))return true;
  if(!k||pop(s)>(binary?2**k:2**(k+1)-1))return false;
  const key=s*8+k;if(seen.has(key))return seen.get(key);
  const z=Q.some(q=>{const a=q.map(x=>x&s).filter(Boolean);
    return a.length>1&&a.every(t=>can(t,k-1));});
  seen.set(key,z);return z;
 }
 if(!can(full,binary?6:5))throw Error("adaptive upper");
}
```

This protects recovery of a labeled optimal inventory under its exact orbit promise. It does not infer which orbit a different packet budget uses, recover the arbitrary lift digits, or solve the terminal auxiliary-witness problem.
