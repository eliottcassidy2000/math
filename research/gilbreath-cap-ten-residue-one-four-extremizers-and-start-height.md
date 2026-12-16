# Exactly four residue-one cap-ten extremizers, none starting through 10^17

Under full gap cap 10 and common residue 1 for absolute differences of successive half-gaps modulo 3, the [exact global wheel ceiling is 32 vertices](https://github.com/eliottcassidy2000/math/blob/8410b18329c2dcfe0dca541697309a1ae4a9b34d/research/gilbreath-cap-eight-through-fourteen-common-residue-prime-ceilings.md). There are exactly **four** normalized fully admissible 32-vertex templates, two of diameter 198 and two of diameter 216, in reflection pairs. The sieve below rules out every one starting at or below **10^17**, unconditionally. Hence at most 31 actual consecutive primes can occur with those constraints in that start range. This does not pin down the actual maximum.

| Diameter | Unique start mod 19# | Extra single-prime guards needed for unconditional compositeness of all skipped sites on one CRT progression |
|---:|---:|---:|
| 216 | 8,903,467 | 6 |
| 198 | 8,275,193 | 4 |
| 198 | 1,424,299 | 4 |
| 216 | 796,007 | 6 |

Here the guard count is a CRT design cost, not a count of actual factors in an unknown prime run. In contrast to an unrestricted gap-cap extremizer, a new interior prime may invalidate the common-residue rule, so length extremality does not automatically force it composite.

## Enumeration and finite height test

Use 19# components cut at gaps over 10. At a component, compute the longest constrained path for each last gap and endpoint, allowing skipped sites. Components with no path of length 32 cannot contribute. If the component fills an unused prime's residue classes, delete each choice of class and split at gaps over ten. Otherwise all its subsets are admissible and one may backtrack **all** states attaining length 32. Any subpath of a length-32 maximizer must achieve the longest path for its ending state, since otherwise substituting a longer one contradicts the length ceiling. Thus backtracking loses none. The exact recursion visits 18 high-enough components, 14 terminal, and gives the four templates:
```
0,4,6,16,24,34,42,52,60,70,72,82,84,94,102,112,114,124,126,136,144,150,154,156,160,166,174,184,192,202,210,216
0,6,14,20,24,26,36,44,54,56,66,68,78,80,90,98,104,108,110,114,120,128,138,146,156,164,170,174,180,188,194,198
0,4,10,18,24,28,34,42,52,60,70,78,84,88,90,94,100,108,118,120,130,132,142,144,154,162,172,174,178,184,192,198
0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216
```

Through 19 each template leaves exactly one allowed residue at each prime. Write start as u+9,699,690 k. For primes 23,...,41 precombine the five constraints on k, then sieve just those progressions up to 10^17. There are 27,806,033 candidates in that front sieve. The last killing primes for the four rows of the table, in order, are 331, 449, 347, 373. Direct primality up to 759 handles every start at most 449 and returns a max of 8 for such starts. Declaring a 32-site prime block needs at most 310 span, so the small-prime replay is complete.

## Sharp number of extra guards

The 216-site-diameter representative with starting residue 8,903,467 has just eight omitted sites still alive at 19#: 30,40,46,100,132,172,196,214. Choose start ≡6 mod23 to cover 40,132 and ≡41 mod71 to cover 30,172, then cover the other four by distinct fresh primes above the diameter. The diameter-198 representative starting at 8,275,193 leaves 38,134,150,168,176; start ≡8 mod23 covers 38,176, then use three fresh primes. Reflections give the other two certificates. Every such additional modulus must be compatible with all 32 marked offsets.

Optimality is the following small finite covering check. At each prime 19<p≤diameter, enumerate the start residues keeping the 32 marks alive and record their masks on the omitted sites. A subset DP chooses at most one such mask per prime and charges one for a chosen prime. Any p above the diameter covers at most one omitted site, and arbitrary fresh such primes can cover the still-uncovered sites, independently by CRT. Minimize the DP cost plus uncovered cardinality. This bound and the witnesses match, proving the 4/6 distinction. Under Dickson either finite guarded progression gives actual *consecutive* realizations; the numerical height exclusion is unconditional.

This is the same named-versus-unmarked distinction as [automatic guards at the unrestricted ceiling](https://github.com/eliottcassidy2000/math/blob/ce9bb71bc66c75b5e8ab8c173350a9120d895713/research/prime-run-extremal-admissibility-automatic-interior-guards.md): when a new site changes the rule being optimized, admissibility and inheritance of consecutiveness separate.

## Replay

```js
function enumerate(){

const P=9699690,A=new Uint8Array(P);
for(const p of [2,3,5,7,11,13,17,19])for(let i=0;i<P;i+=p)A[i]=1;
const isP=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const ps=Array.from({length:500},(_,i)=>i).filter(p=>p>=23&&isP(p));
const G=10,c=1,K=32,W=G/2+1,C=new Map();let v=[];
function save(){if(v.length>=K){const z=v.map(x=>x-v[0]);C.set(z.join(),z);}v=[];}
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){if(v.length&&x-v.at(-1)>G)save();v.push(x);}save();
function tab(v){let best=1,D=new Uint8Array(v.length*W);for(let j=0;j<v.length;j++)for(let i=j-1;i>=0&&v[j]-v[i]<=G;i--){const d=(v[j]-v[i])/2,k=j*W+d;let t=2;
 for(let h=1;h<W;h++)if(Math.abs(d-h)%3===c)t=Math.max(t,D[i*W+h]+1);
 D[k]=t;best=Math.max(best,t);
}return {best,D};}
let queue=[...C.values()],seen=new Set(),Pats=new Map(),terminal=0,visited=0;
while(queue.length){let v=queue.pop(),s=v.join();if(seen.has(s))continue;seen.add(s);const {best,D}=tab(v);if(best<K)continue;visited++;
 const p=ps.find(p=>p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(p){for(let r=0;r<p;r++){let a=[];const take=()=>{if(a.length>=K)queue.push(a.map(x=>x-a[0]));a=[];};for(let x of v)if(x%p!==r){if(a.length&&x-a.at(-1)>G)take();a.push(x);}take();}continue;}
 if(best!==K)throw Error("ceiling");terminal++;
 function back(j,d,l,path){const i=v.indexOf(v[j]-2*d);if(l===2){let z=[...path,v[i]].reverse().map(x=>x-v[i]);Pats.set(z.join(),z);return;}
  for(let h=1;h<W;h++)if(Math.abs(d-h)%3===c&&D[i*W+h]===l-1)back(i,h,l-1,[...path,v[i]]);
 }
 for(let j=0;j<v.length;j++)for(let d=1;d<W;d++)if(D[j*W+d]===K)back(j,d,K,[v[j]]);
}
return {V:[...Pats.values()],terminal,visited,seen:seen.size};
}
function certify(v,U,cap,M){

const primes=Array.from({length:450},(_,i)=>i).filter(p=>p>=23&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const rows=[];
for(let ti=0;ti<v.length;ti++){
 const groups=primes.map(p=>{const P=BigInt(p),a=Number(U[ti]%P),b=Number(M%P),miss=new Uint8Array(p);for(const d of v[ti])miss[(p-d%p)%p]=1;return Uint8Array.from({length:p},(_,k)=>!miss[(a+b*k)%p]);});
 let period=1,L=[0];const stages=5;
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
const {V,terminal,visited}=enumerate();
if(V.length!==4||terminal!==14||visited!==18)throw Error("geometry");
const small=[2,3,5,7,11,13,17,19], M=9699690n, U=[];
for(const v of V){
 let u=0n,m=1n;
 for(const p of small){const b=BigInt(p),a=Array.from({length:p},(_,r)=>r).filter(r=>v.every(x=>(r+x)%p));
  if(a.length!==1)throw Error("address");let j=0n;while((u+j*m)%b!==BigInt(a[0]))j++;u+=j*m;m*=b;}
 U.push(u);
}
function guard(v,u){
 const D=v.at(-1),rem=Array.from({length:D+1},(_,i)=>i).filter(i=>!v.includes(i)&&small.every(p=>(u+BigInt(i))%BigInt(p)!==0n));
 let S=new Map([[0,0]]);
 for(let p=23;p<=D;p++){
  if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))continue;
  const options=new Set();for(let r=0;r<p;r++)if(v.every(x=>(x+r)%p)){let b=0;rem.forEach((x,i)=>{if((x+r)%p===0)b|=1<<i;});if(b)options.add(b);}
  const T=new Map(S);for(const [a,d] of S)for(const b of options){const m=a|b;T.set(m,Math.min(d+1,T.get(m)??Infinity));}S=T;
 }
 let out=Infinity;
 for(const [a,d] of S){let missed=0;rem.forEach((_,i)=>{if(!(a>>i&1))missed++;});out=Math.min(out,d+missed);}
 return out;
}
const Z=certify(V,U,10n**17n,M);
if(Z.some(x=>x.smallest!==null)||Z.reduce((a,b)=>a+b.initial,0)!==27806033||Math.max(...Z.map(x=>x.last))!==449)throw Error("sieve");
if(V.map((v,i)=>guard(v,U[i])).sort().join()!=="4,4,6,6")throw Error("guards");
let sm=[];for(let x=3;x<=759;x+=2)if(Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p))sm.push(x);
let best=0;
for(let i=0;sm[i]<=449;i++){let j=i+1,g;for(;j<sm.length;j++){let d=(sm[j]-sm[j-1])/2;if(2*d>10||g!==undefined&&Math.abs(d-g)%3!==1)break;g=d;}best=Math.max(best,j-i);}
if(best!==8)throw Error("low exceptions");
```
