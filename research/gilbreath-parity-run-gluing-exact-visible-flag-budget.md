# Gluing odd runs gives an exact visible-carry surcharge

The [sharp bound for one odd run](https://github.com/eliottcassidy2000/math/blob/f9b4b13c459deb2ef4abf5e00fa711a74999d665/research/gilbreath-odd-run-sawtooth-and-isolated-cone-flag-budget.md) treats its starting height as freely chosen. Successive runs in one row cannot all choose the same starting parity. This gives an exact correction for any prescribed binary difference word in a bounded-height row. It is a bound on flags, not on the eventual leading value.

## Exact fixed-start and unknown-start counts

Translate an integer source interval of width B to [0,B], with B>=1. Visible flags here mean strictly descending comparisons whose differences are odd. Let the target word prescribe the parity of every absolute difference. Decompose its 1s into maximal runs of lengths n_i. Define L=B+1 for B odd, and L=B for B even (so L is always even). Call a run critical when n_i≥B and n_i≡B mod L. Separate critical runs into two classes by the parity of the total number of 1s before the run; let N0,N1 count the classes. Put
```
b = sum_i max(0, ceil((n_i−B)/L)).
```
With first source value of parity p relative to the translated interval, the exact minimum is b+N_(1−p). If that parity is not specified, the exact minimum is
```
b + min(N0,N1).
```
This last term is a glue cost. Counting each run in isolation can miss it, even though every individual run bound is sharp.

**Proof.** A run starting in parity q can start no lower than q. Its upward comparisons each climb by at least one and its downward comparisons can drop by at most L−1, the largest odd integer at most B. The net climb is at most B−q, forcing c_q(n)=max(0,ceil((n−B+q)/L)) descents. Start at q, climb by ones to B, drop by L−1, and climb by ones again. Truncating this rule after n comparisons attains c_q(n). At a zero difference bit between runs, one may move directly to the smallest value of the current parity, since any even comparison contributes no odd flag. Thus the local minima glue whenever their starts have the dictated parities. That parity is p plus the total number of preceding 1s, independently of any heights chosen. The difference c_1(n)−c_0(n) is one exactly for critical lengths and zero otherwise. This gives both formulas and constructs a witness.

At B=1, the source is binary; all its odd edges toggle, all other edges stay put. The exact formula reduces to half the total odd edges, rounded down if the initial value is 0, up if it is 1. At B=2, even-length runs of length at least two are critical, and odd-length runs can switch which even runs pay. In particular the count is not a function only of the run multiset.

## Actual consecutive-prime replay

Normalize consecutive odd-prime gaps by 2, using all odd primes at most 4,000,000. For six marked parent depths and four caps the replay scans 262,274 nonsingleton maximal cap components and checks the fixed-start inequality. Examples:

- Parent depth 30, cap 2: the initial component from prime 3 through dependency prime 15,749 has 1,805 parent values. The independent run sum is 152. Gluing raises the unknown-start bound to 228 and the correctly marked starting parity raises it to 236. There are 453 actual visible descents.
- Parent depth 126, cap 1: the entire finite parent row is binary (the first all-binary row for this tape). There are 142,217 odd edges. The isolated-run bound is only 48,067. Gluing gives 71,108 without the first parity, and the actual initial value is 1, giving the exact 71,109 observed descents. The final dependency prime is 3,999,971.

This uses the input starting at the odd prime 3 in the normalized gap model. It neither bounds the first all-binary depth uniformly in the prime cutoff nor controls the original wall starting at 2.

The transfer from the [signed Latin loop read](https://github.com/eliottcassidy2000/math/blob/0dd19180792b93944127be58ceb74fe185c608dc/research/moore57-latin-bundle-three-ordinary-reads-and-signed-cycle-law.md) is to keep a common initial bit instead of optimizing every component as if its sign were free. Here the transport is the parity of the intervening run length, and the coupling is an exact term rather than a heuristic analogy.

```js
const N=4_000_000,Bs=[1,2,3,4], target=new Set([2,6,14,30,62,126]);
const not=new Uint8Array(N+1), primes=[];
for(let i=2;i<=N;i++)if(!not[i]){if(i>2)primes.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)not[j]=1;}
let x=Int32Array.from(primes.slice(1),(v,i)=>(v-primes[i])/2);
const best={},tight={};let scans=0, firstBinary=null;
for(let t=0;t<=126;t++){
 if(firstBinary===null&&x.every(a=>a<=1))firstBinary=t;
 if(target.has(t))for(const B of Bs){
  const period=B+(B%2),key=t+":"+B;
  for(let l=0;l<x.length;){
   if(x[l]>B){l++;continue;}let u=l;while(u+1<x.length&&x[u+1]<=B)u++;
   let phase=0,n0=0,n1=0,base=0,obs=0,odd=0,run=0;
   const finish=()=>{if(!run)return;
    base+=Math.max(0,Math.ceil((run-B)/period));
    if(run>=B&&(run-B)%period===0){if(phase)n1++;else n0++;}
    phase^=run&1;run=0;};
   for(let i=l;i<u;i++){const d=x[i+1]-x[i];if(d&1){odd++;run++;if(d<0)obs++}else finish();}
   finish();
   const extra=Math.min(n0,n1), bound=base+extra, fixed=base+((x[l]&1)?n0:n1);
   if(obs<fixed)throw Error("inequality");
   const cand={t,B,l,u,length:u-l+1,odd,base,n0,n1,extra,bound,fixed,obs,p0:primes[l],p1:primes[u+t+1]};
   if(!best[key]||extra>best[key].extra)best[key]=cand;
   if(obs===bound&&(!tight[key]||extra>tight[key].extra))tight[key]=cand;
   if(u>l)scans++;
   l=u+1;
  }
 }
 if(t<126){const y=new Int32Array(x.length-1);for(let j=0;j<y.length;j++)y[j]=Math.abs(x[j+1]-x[j]);x=y;}
}
return {scans,firstBinary,best,tight};
```
