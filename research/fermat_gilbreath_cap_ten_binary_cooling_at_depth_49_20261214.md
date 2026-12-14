# Cap-ten Gilbreath windows become binary by depth 48

Normalize gaps by g/2−1 and count depth from the gap row. **In every block of consecutive odd primes with all gaps at most ten, every defined cell at depth at least 49 is 0 or 1.** This strengthens the [height-three cutoff at depth 31](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc). The proof uses exact finite certificates and does not claim that 48 is the optimal depth. Unlike the [global inverse theorem of Chase, Hunter and Tao](https://arxiv.org/html/2607.08712v1#S1.SS4), the bound here applies only inside a single constant-gap-cap window. It cannot justify replacing the unbounded prime-gap array by a binary one.

## Parity fixes the address, not merely the height

From depth 31 the preceding theorem gives cap two. If a depth-48 apex were two, every depth-31 ancestor in its cone would be either zero or two (exact endpoint lemma). Since the 31st Pascal row is all odd, the parity of each of those ancestors is the parity sum of 32 consecutive normalized gaps. These sums vanish exactly when the first sum is even and the gap parities repeat after 32 positions. In offset coordinates this is equivalent to t_(i+32)≡t_i mod 2 for every available pair of positions: subtracting one from each of the 32 half-gaps does not affect their sum mod 2. Thus two side-by-side address lanes have the *same offset parity*, while their heights still need to be tested by actual absolute differences.

## Represent all long gap words without scanning prime starts

There are 50 prime positions for depth 48. For primes above 41, each prime in the wheel has at least one missing offset residue. In the base wheel 3,5,7,11,13,17,19 shift the missing classes to zero by CRT. Any possible 50-position word lies in one component of the sorted wheel survivors joined across successive gaps at most five in half-gap units. State coordinates are half-prime residues, well defined because two is invertible at every wheel prime. Conversely transition paths take arbitrary subsets of a component, subject to the original step bound; one must not assume that the selected primes are consecutive *wheel survivors*.

For each next prime 23,29,31,37,41, if the current component already misses a class keep it. Otherwise branch on which residue is missing, remove it, and split again at every jump larger than five. Components with fewer than 50 sites can be discarded irreversibly. Translation-normalized duplicates are harmless: later tests again range over all missing residues. Thus this finite search covers all possibilities for actual primes >41, and overapproximating the primes by any selected subsets is safe for the upper bound.

Scan pairs of paths starting at offsets 0 and 32 of the selected sequence (the index within the component is free), forcing equal parity along both. Bridge the first path's endpoint to the second start with the required number of steps. Of the resulting 178,638 presentations, all have actual folded apex at most one. Some presentations can duplicate the same word, since larger admissible components may overlap. Primes starting at 3 through 41 are checked independently by trial division: every window of 50 consecutive odd primes starting there contains a gap above ten. A bound on all depth-48 cells propagates to later depths because differences of bits are bits.

For scale, the consecutive-prime block 4201, 4211, 4217, 4219, 4229, 4231, 4241, 4243, 4253, 4259, 4261, 4271, 4273, 4283, 4289 has height two at depth 13. That actual example is distinct from the depth-30 *wheel-only* height-three witness. Nothing here rules out intermediate height-two depths.

## Replay (JavaScript)

```js
const P=[3,5,7,11,13,17,19];const M=P.reduce((a,b)=>a*b,1);const all=[];for(let x=1;x<M;x++)if(P.every(p=>x%p))all.push(x);const edge=all.findIndex((x,i)=>all[i+1]-x>5);const comps=[];let c=[];for(let k=1;k<=all.length;k++){const j=(edge+k)%all.length;const x=all[j]+(j<=edge?M:0);if(c.length&&x-c.at(-1)>5){if(c.length>=35)comps.push(c);c=[];}c.push(x);}if(c.length>=35)comps.push(c);comps.sort((a,b)=>b.length-a.length);
function sieve(N){let cs=comps.filter(c=>c.length>=N).map(c=>c.map(x=>x-c[0]));const ps=[23,29,31,37,41],levels=[];for(const p of ps){const next=new Map();for(const c of cs){let counts=Array(p).fill(0);for(const x of c)counts[x%p]++;if(counts.includes(0)){next.set(c.join(),c);continue;}for(let r=0;r<p;r++){if(c.length-counts[r]<N)continue;let group=[];for(const x of c)if(x%p!==r){if(group.length&&x-group.at(-1)>5){if(group.length>=N){const v=group.map(t=>t-group[0]);next.set(v.join(),v);}group=[];}group.push(x);}if(group.length>=N){const v=group.map(t=>t-group[0]);next.set(v.join(),v);}}}cs=[...next.values()];levels.push([p,cs.length,cs.reduce((a,c)=>Math.max(a,c.length),0)]);if(cs.length===0)break;}return{cs,levels};}
function pairScan(cs,n){let tested=0;const wins=new Map(), two=n-33, mid=32-two;for(const c of cs){if(c.length<n)continue;const arr=new Uint8Array(n-1),k=c.length;const next=c.map((x,i)=>{const q=[];for(let j=i+1;j<k&&c[j]-x<=5;j++)q.push(j);return q});function apex(){tested++;const a=Int8Array.from(arr,x=>x-1);for(let i=a.length-1;i>=1;i--)for(let j=0;j<i;j++)a[j]=Math.abs(a[j+1]-a[j]);if(a[0]===2)wins.set(arr.join(),[...arr]);}
for(let a=0;a<=k-n;a++){for(let b=a+32;b<=k-1-two;b++){if((c[a]^c[b])&1)continue;const D=Array.from({length:mid+1},()=>new Uint8Array(k));D[0][b]=1;for(let r=1;r<=mid;r++)for(let i=b-1;i>=a;i--)for(const z of next[i])if(D[r-1][z]){D[r][i]=1;break;}
const memo=new Map();function live(i,j,r){if(j+r>=k||i+r>b-mid)return false;const id=(r*k+i)*k+j;if(memo.has(id))return memo.get(id);let y=!r?!!D[mid][i]:false;if(r)outer:for(const x of next[i])for(const z of next[j])if(!((c[x]^c[z])&1)&&live(x,z,r-1)){y=true;break outer;}memo.set(id,y);return y;}
function bridge(i,r){if(!r){apex();return;}for(const x of next[i])if(D[r-1][x]){arr[32-r]=c[x]-c[i];bridge(x,r-1);}}
function pair(i,j,r){if(!r){bridge(i,mid);return;}for(const x of next[i])for(const z of next[j])if(!((c[x]^c[z])&1)&&live(x,z,r-1)){arr[two-r]=c[x]-c[i];arr[32+two-r]=c[z]-c[j];pair(x,z,r-1);}}
if(live(a,b,two))pair(a,b,two);
}}
}return[n,tested,wins.size,[...wins.values()].slice(0,6)];}
const out=pairScan(sieve(50).cs,50);
if(out[1]!==178638||out[2]!==0)throw Error(out);
const pr=[];for(let n=3;n<5000;n+=2){let ok=true;for(let p=3;p*p<=n;p+=2)if(n%p===0){ok=false;break}if(ok)pr.push(n);}
for(let i=0;pr[i]<=41;i++)if(!pr.slice(i+1,i+50).some((p,j)=>p-pr[i+j]>10))throw Error("small prime exception");
const w=pr.filter(p=>4201<=p&&p<=4289).slice(1).map((p,i)=>{const a=pr.indexOf(4201);return(p-pr[a+i])/2-1;});
for(let n=w.length-1;n>0;n--)for(let i=0;i<n;i++)w[i]=Math.abs(w[i+1]-w[i]);
if(w[0]!==2)throw Error("actual example");
console.log(out);
```
