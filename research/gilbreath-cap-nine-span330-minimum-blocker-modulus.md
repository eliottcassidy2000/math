# The span-330 cap-nine extremizer has a unique minimum blocker modulus

For the [rigid 28-cell word](https://github.com/eliottcassidy2000/math/blob/9ede0209c24cf465d2ea4c61cdd34836ee3e6564/research/gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md), [Hadamard's sharp budget](https://github.com/eliottcassidy2000/math/blob/ce7f165daf4dcc04ec0ad13c8e089e01854c9fab/research/hadamard-gilbreath-cap-nine-fourteen-blocker-primes.md) is 14 extra primes above 17. Optimizing their product gives the unique set

    19,23,29,31,37,41,43,47,53,61,67,73,79,149.

Their product is 224186651413621443912583. Including the forced wheel 255255, the minimum modulus (without the common parity factor) is **57224763706583941665906373665**, about 0.354 times the previous certificate. The covering residue assignment at that modulus is unique for the forward orientation; reversal produces its reflected assignment.

In half-offset units the chosen residue classes contain the following surviving holes. A single overlap at 6 is allowed and is listed twice.

    19: 69 88 126     23: 25 48 94    29: 6 93 151      31: 30 123 154
    37: 21 58        41: 109         43: 6 49 135      47: 34 81
    53: 1 160        61: 18 79       67: 66 133        73: 45 118
    79: 60 139       149: 4 153

Combining n≡72461 mod 255255 and n+2x≡0 at the chosen hole classes yields n≡14900032145874428166573566996 modulo the displayed modulus. The reflected class is n≡42324731560709513499332806339. The first forward representative is even (so add the modulus for the first odd one); the reflected representative is odd. These are modular certificates, not starts of verified consecutive-prime runs. The selected forms are admissible for the same reason as in the original witness: all primes through 31 are assigned without touching a selected site, and a larger prime cannot be exhausted by 32 sites. Infinitely many runs satisfying this minimum fence would follow from the simultaneous-prime conjecture on the selected linear forms.

## Why the search is global

Use the sharp count-14 theorem for the lower bound on label count. Fifteen or more labels cannot improve the displayed product, since even the first fifteen primes above 17 have product 6302804582360135762079263. All allowed labels above 165 are interchangeable for singleton coverage: modulo any such prime the half-offsets in [0,165] are distinct. If an optimal 14-set had a label above the fourteenth prime past 165 (239), replace one such prime by a smaller unused prime in that bank, covering the same hole without hitting any other site. So the finite prime cutoff does not truncate a better solution.

Enumerate the 14-subsets with product at most the displayed product. There are exactly **1,186**. On each set form all allowed class masks (without deleting overlaps), then branch on an uncovered hole with fewest available labels. Remove the selected prime from the available set after choosing its class. The capacity pruning sums, over available primes, the maximum number of uncovered holes that one residue at that prime can cover; it only overestimates. Exactly one of the 1,186 sets covers the holes. Replaying all covers for that set gives the one assignment above. Distinct prime sets have distinct products, so there is no tie at the optimal product hidden by the ordering.

This transfers the [span-200 minimum modulus idea](https://github.com/eliottcassidy2000/math/commit/5c71a58c6a61507f296781cb53ea3a05b8b3cee4) to a different host. It uses the [atlas's joint capacity test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) without conflating prime count with modulus size. In particular minimizing the number of blockers alone leaves a factor of almost three in the certificate.

## Integer replay

```js
const word="3732184878487626781518151878489",sites=[0];
for(const d of word)sites.push(sites.at(-1)+Number(d));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const holes=Array.from({length:166},(_,i)=>i)
 .filter(i=>!sites.includes(i)&&gcd(72461+2*i,255255)===1);
const isP=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>=2;};
const bank=Array.from({length:222},(_,i)=>i+18).filter(isP).map(p=>{
 const S=new Map();
 for(let i=0;i<holes.length;i++){
  const r=holes[i]%p;if(sites.every(x=>x%p!==r))S.set(r,(S.get(r)||0)|(1<<i));
 }
 return [p,[...S]];
});
function sol(bank,max=1){
const n=bank.length,full=0x7fffffff,pc=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const candidates=Array.from({length:31},(_,i)=>bank.flatMap(([p,ss],j)=>ss.filter(([r,m])=>m&(1<<i)).map(([r,m])=>[j,r,m])));
const seen=new Set(),ans=[];let nodes=0;
function dfs(todo,avail,list){if(!todo){ans.push(list);return ans.length>=max;}
 const key=todo+','+avail;if(max===1&&seen.has(key))return false;
 let capacity=0;for(let j=0;j<n;j++)if(avail&(1<<j)){let z=0;for(let [,m]of bank[j][1])z=Math.max(z,pc(m&todo));capacity+=z;}if(capacity<pc(todo))return false;
 nodes++; let use=null;for(let i=0;i<31;i++)if(todo&(1<<i)){
 const kk=candidates[i].filter(([j])=>avail&(1<<j));if(!kk.length)return false;if(!use||kk.length<use.length)use=kk;}
 use.sort((a,b)=>pc(b[2]&todo)-pc(a[2]&todo)||a[0]-b[0]);
 for(const [j,r,m] of use)if(dfs(todo&~m,avail^(1<<j),[...list,[bank[j][0],r,m]]))return true;
 if(max===1)seen.add(key);return false;}
dfs(full,(1<<n)-1,[]);return {nodes,ans};
}
const upper=224186651413621443912583n;
let checked=0, live=[];
function enumerate(from,k,prod,ss){
 if(!k){checked++;const x=sol(ss);if(x.ans.length)live.push([prod,ss]);return;}
 for(let i=from;i<=bank.length-k;i++){
  let lower=prod;for(let j=i;j<i+k;j++)lower*=BigInt(bank[j][0]);
  if(lower>upper)break;
  enumerate(i+1,k-1,prod*BigInt(bank[i][0]),[...ss,bank[i]]);
 }
}
enumerate(0,14,1n,[]);
if(checked!==1186 || live.length!==1 || live[0][0]!==upper)throw Error("product replay");
const out=sol(live[0][1],1000000).ans;
if(out.length!==1)throw Error("assignment replay");
let n=72461n,m=255255n;
for(const [p,r] of out[0]){
 const P=BigInt(p);while((n+2n*BigInt(r))%P)n+=m;m*=P;
}
if(n!==14900032145874428166573566996n || m!==57224763706583941665906373665n)
 throw Error("CRT replay");
```
