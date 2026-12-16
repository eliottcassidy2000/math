# Gap-ten prime runs: 74 excluded through 10^24, 75 through 10^28

The [gap-ten wheel ceiling](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md) is 75, and its six 75-site patterns are admissible as abstract offsets. A second, **height-bounded** sieve gives:

- No run of 75 consecutive primes with all full gaps ≤10 can **start at or below 10^28**. Hence starts up to that height have at most 74 primes in their run.
- No run of 74 consecutive primes with that gap cap can **start at or below 10^24**. Hence starts up to that smaller height have at most 73 primes in their run.

These are unconditional computational bounds on actual primes, not a search for prime tuples by trial division. They do not exclude runs above the respective heights or demonstrate existence near either bound.

## Why these are complete searches

Above 229, every point of the proposed run has to be a unit mod all the primes used here. Start with the reduced-residue components of 19#, cut at every gap >10, and for each new prime in 23,...,73 remove one entire residue class, cut again, discard components below 74, and normalize. This is [the original exact wheel recursion](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md) with one more retained layer. Any genuinely prime subset with at least 74 members remains in one component at each step: crossing a gap of the larger candidate set would violate its gap cap. At prime 73 all components have size 74 or 75; for a run of 74 also take every gap-preserving deletion of one point from a 75-component. The resulting 74-site catalogue has 154 distinct normalized patterns. Exactly six have 75 points.

For each pattern V and each admissible start class u modulo M=41#=304250263527210, write the start x=u+kM. The six 75-patterns each have a **unique** u, and the 74-patterns give 184 (pattern,u) pairs. The 75 first-start classes, sorted, are:
```
88623683675687  112089261020897  145983983852867
158266279673893 192161002505863  215626579851073
```
Reflection pairs sum to M−450. For prime p>41, a surviving multiplier k must avoid exactly the residues satisfying u+kM≡−v for some v∈V. Enumerate first the retained congruence classes for the first 5 such primes (74 sites), or first 7 (75 sites), then scan only those progressions through the height bound. Test the remaining primes up to 229; every remaining multiplier is killed. Through the five-prime front wheel there are 13,706,304 weighted (pattern,start) candidates for the 74 search and they are all killed by 137. The 75 search has 195,684,622 through the seven-prime front wheel; the latest killing prime is 229. Starts ≤229 are checked separately with ordinary primes through 969: a putative 75-run starting there would end at or before 229+74·10. The maximum there for such starts is 30.

This makes precise why eventual admissibility is not evidence of a small-height instance. The named first cell matters: reduction modulo 41# pins it down before the larger wheels run. A conditional eventual Dickson lift is consistent with either finite exclusion.

## Replay

```js
function patterns(){
 const small=[2,3,5,7,11,13,17,19],W=small.reduce((a,b)=>a*b), N=74,G=10;
 const mark=new Uint8Array(W);
 for(const p of small)for(let a=0;a<W;a+=p)mark[a]=1;
 let V=[],v=[];
 const save=()=>{if(v.length>=N)V.push(v.map(x=>x-v[0]));v=[];};
 for(let x=23;x<=W+1;x+=2)if(!mark[x%W]){
   if(v.length&&x-v.at(-1)>G)save();v.push(x);
 }save();
 const history=[];
 for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
  const next=new Map();
  for(const a of V)for(let r=0;r<p;r++){
   let t=[];
   function add(){if(t.length>=N){const z=t.map(x=>x-t[0]);next.set(z.join(),z);}t=[];}
   for(const x of a)if(x%p!==r){if(t.length&&x-t.at(-1)>G)add();t.push(x);}add();
  }
  V=[...next.values()];history.push([p,V.length,Math.max(...V.map(x=>x.length))]);
 }
 const C=new Map(),D=new Map();
 for(const v of V){
   if(v.length===74)C.set(v.join(),v);
   else if(v.length===75){D.set(v.join(),v);for(let j=0;j<v.length;j++){const a=v.filter((_,i)=>i!==j);const z=a.map(x=>x-a[0]);if(z.slice(1).every((x,i)=>x-z[i]<=10))C.set(z.join(),z);}}
   else throw Error("unaccounted larger component");
 }
 return {V74:[...C.values()],V75:[...D.values()],history};
}
function classes(V){
 const P=[2,3,5,7,11,13,17,19,23,29,31,37,41],VV=[],U=[];
 for(const v of V){
  let M=1n,S=[0n];
  for(const p of P){let T=[],d=BigInt(p),F=new Uint8Array(p);
   for(const a of v)F[(p-a%p)%p]=1;
   for(const x of S)for(let k=0n;k<d;k++){let t=x+k*M;if(!F[Number(t%d)])T.push(t);}
   S=T;M*=d;
  }
  for(const u of S){VV.push(v);U.push(u);}
 }
 return [VV,U];
}
function certify(v,U,cap,stages){
const M=304250263527210n;
const primes=Array.from({length:230},(_,i)=>i).filter(p=>p>=43&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const rows=[];
for(let ti=0;ti<v.length;ti++){
 const groups=primes.map(p=>{const P=BigInt(p),a=Number(U[ti]%P),b=Number(M%P),miss=new Uint8Array(p);for(const d of v[ti])miss[(p-d%p)%p]=1;return Uint8Array.from({length:p},(_,k)=>!miss[(a+b*k)%p]);});
 let period=1,L=[0];
 for(let j=0;j<stages;j++){
 const p=primes[j],G=groups[j],N=[];
 for(const x of L)for(let b=0;b<p;b++)if(G[(x+b*period)%p])N.push(x+b*period);
 L=N;period*=p;
 }
 const K=Number((cap-U[ti])/M);if(!Number.isSafeInteger(K+period))throw Error("arithmetic");
 const seen=new Uint32Array(primes.length+1);let smallest=null;
 for(let b=0;b<=K;b+=period)for(const x of L){const k=b+x;if(k>K)continue;seen[stages]++;let j=stages;while(j<primes.length&&groups[j][k%primes[j]]){j++;seen[j]++;}
 if(j===primes.length&&(smallest===null||k<smallest))smallest=k;}
 const last=Array.from(seen).findIndex((x,i)=>i>=stages&&x===0);
 rows.push({ti,period,classes:L.length,K,smallest,last:last<0?null:primes[last-1],initial:seen[stages]});
}
return rows;
}
const {V74,V75}=patterns();
const [v,u]=classes(V74),[w,b]=classes(V75);
if(V74.length!==154||V75.length!==6||v.length!==184||w.length!==6)throw Error("geometry");
for(const [a,b,c,d,count,kill] of [[v,u,10n**24n,5,13706304,137],[w,b,10n**28n,7,195684622,229]]){
  const O=certify(a,b,c,d);
  if(O.some(z=>z.smallest!==null)||O.reduce((s,z)=>s+z.initial,0)!==count||Math.max(...O.map(z=>z.last))!==kill)throw Error(JSON.stringify(O));
  console.log(count,kill);
}
const primes=Array.from({length:970},(_,i)=>i).filter(x=>x>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(d=>x%d));
let best=0,len=0,start=0,prev=-100;
for(const q of primes){if(q-prev>10){start=q;len=0;}prev=q;len++;if(start<=229)best=Math.max(best,len);}
if(best!==30)throw Error("small prime exception");
```
