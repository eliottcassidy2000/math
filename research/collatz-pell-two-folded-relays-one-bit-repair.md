# Two folded Pell relays need just one repair bit

On the named length-(32,32) integer Collatz witness family, fix the zero-chain coarse cell ending at B=14582 mod 37643, and fix the branch. The target is the first fine 37643 digit. The least unassisted prime relay is [3162011](https://github.com/eliottcassidy2000/math/blob/0786528eb3cab014024d6fa0771a0c2a424a6968/research/collatz-pell-unfolded-relays-37643-and-3162011.md). **Instead, read B mod 225859 and one fixed binary predicate of B mod 752861. This recovers the same digit on either branch, without an extra nuisance-phase mark.** The predicate can depend on the branch and the named coarse cell. This is not a branch decoder or a descent proof.

## Exact folded models

In the norm-30 chart `(6+sqrt(6)) U^e`, with `U=5+2sqrt(6)`, use e=t+D j where D=3996625836 and t=487599397 or 1486755856 for the odd and even branches. These parameters hold the critical mod-41 phase and every lower zero digit through the coarse 37643 address. The target is affine bijective in d=j mod p, p=37643, since the 37643 return is regular, both state coordinates are units, and p does not divide D. Fixing a dyadic rung and the original odd guard does not remove any j phases used below: the residual prime factors p and 5 are coprime to the acceptance period, with the shared mod-3 and mod-4 bits already accounted for. Choose a sufficiently large CRT representative to retain the real first meetings.

The two boards have these reflections on d:
 
| branch | 225859 | 752861 |
| -- | -- | -- |
| odd | d ↦ 12366−d | d ↦ 27570−d |
| even | d ↦ 31187−d | d ↦ 8748−d |

The first board has 18,822 reads on its 37,643 states, so exactly one singleton and 18,821 pairs; each pair is the indicated reflection. The second board has an additional five-way phase, already included in the scan of 188,215 states. Every equality on that board projects to either the same d or the indicated second reflection. In particular one must not identify its five nuisance phases with the five possible digits. These facts are exact modular comparisons on the actual affine seed label, not on a proxy height. The replay checks them on both branches.

## One bit after the first read, with no promise about the nuisance phase

Let R1 and R2 be the two involutions on F_p. Their fixed vertices differ. The graph made of both reflection matchings, ignoring loops, is connected: their composition is translation by the nonzero difference of their centers' doubled values, which generates F_p. Each matching has one fixed vertex, so the connected graph is an alternating path. Contract the R2 edges; the result is a path on (p+1)/2 vertices. Color that path alternately 0 and 1. This color is constant on every fiber of the second observed address, even across its five nuisance phases, and differs between the two candidates at every ambiguous first address. Thus the second observer can return just the color of its address, as a fixed binary predicate independent of the first answer. Zero repair bits cannot work because the first board has pairs. For a uniform input digit an adaptive observer skips that bit exactly on the singleton, giving expected extra read cost 37642/37643. As in the atlas distinction between precision and a marked comparison, a tiny orientation mark repairs the fold without a larger unrestricted modulus.

## Exact replay (JavaScript / BigInt)

```js

const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}

const p0=37643,D=3996625836n;
for(const [t,C1,C2] of [[487599397n,12366,27570],[1486755856n,31187,8748]]){
 const tab=[];
 for(const [q,total,C] of [[225859n,p0,C1],[752861n,5*p0,C2]]){
   let state=mul(seed,pw(t,q),q),u=pw(D,q);const m=new Map;
   for(let j=0;j<total;j++,state=mul(state,u,q)){
      const z=label(state[0],q),d=j%p0;
      if(m.has(z)){const old=m.get(z); assert(old===d||(old+d)%p0===C,"reflection");}
      else m.set(z,d);
   }
   tab.push(m);
 }
 assert(tab[0].size===18822&&tab[1].size===94108,"fold counts");
 const R=(c,d)=>(c-d+p0)%p0;
 const col=new Int8Array(p0).fill(-1),queue=[0];col[0]=0;
 for(let i=0;i<queue.length;i++){
   const a=queue[i];
   for(const [z,b] of [[R(C2,a),col[a]],[R(C1,a),1-col[a]]]){
      if(z===a)continue;
      if(col[z]===-1){col[z]=b;queue.push(z);}else assert(col[z]===b,"one-bit constraints");
   }
 }
 assert(queue.length===p0,"connected");
 const seen=new Set;
 let state=mul(seed,pw(t,225859n),225859n),u=pw(D,225859n);
 for(let j=0;j<p0;j++,state=mul(state,u,225859n)){
   const code=String(label(state[0],225859n))+":"+col[j];
   assert(!seen.has(code),"one-bit decoder");seen.add(code);
 }
}

```

## If the branch is not given: exactly two repair bits

Ramanujan's [two-reflection note](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md) shows that the 752861 address determines the branch. The two branch address sets are disjoint (94,108 per branch). At 225859 the actual first-fine-digit lists are identical on the two branches, after translating j into the actual 37643 fine digit. Thus every nonsingleton address leaves four possibilities (two fine digits on each of two branches), and the singleton leaves two. A fixed two-bit predicate of the 752861 address is optimal when both outputs are needed: one bit for its branch and one for that branch's path color. No separate mod-5 read is needed. When adaptive, the singleton takes only the branch read, for mean extra cost 2−1/37643 under uniform digit.

Append to the replay:
```js
{
 const p=37643n,D=3996625836n,t=[487599397n,1486755856n];
 function read(e){
   const m=p*p;
   return mod((92064214136n+2n*3n**18n*mul(seed,pw(e,m),m)[0]**2n)
       *pow(prime,m-p-1n,m),m);
 }
 const m=new Map,sets=[];
 for(let k=0;k<2;k++){
   let e=t[k],q=225859n,x=mul(seed,pw(e,q),q),u=pw(D,q);
   const b=read(e),s=mod(read(e+D)-b,p*p)/p;
   assert(b%p===14582n,"coarse seed");
   for(let j=0n;j<p;j++,x=mul(x,u,q)){
     const z=label(x[0],q),d=mod((b-14582n)/p+s*j,p);
     if(!m.has(z))m.set(z,[new Set,new Set]);m.get(z)[k].add(d);
   }
   q=752861n;x=mul(seed,pw(e,q),q);u=pw(D,q);const set=new Set;
   for(let j=0n;j<5n*p;j++,x=mul(x,u,q))set.add(label(x[0],q));
   sets.push(set);
 }
 const count=[0,0];
 for(const [a,b] of m.values()){
   assert(a.size===b.size&&[...a].every(v=>b.has(v)),"identical digit fibers");
   count[a.size-1]++;
 }
 assert(count.join()==="1,18821","fiber census");
 assert(sets.every(s=>s.size===94108)&&[...sets[0]].every(z=>!sets[1].has(z)),
        "disjoint branch images");
}
```
