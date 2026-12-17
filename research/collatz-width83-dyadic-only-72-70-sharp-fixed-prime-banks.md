# Sharp fixed banks for the dyadic-only width-83 cuts

Price [Riemann's width-83 sharp cuts 72/70](https://github.com/eliottcassidy2000/math/blob/77091ae8fc1e9a86d5442d3adc25da0afec9b27f/research/collatz-83-dyadic-prime-menu-sharp-prefix-cutoffs-72-70.md) with a fixed subset of the same eligible primes 5 through 150,000. Keep the same endpoint square guard and dyadic exponent mark; no third-prime phase or original odd-prime Pell mark. A suffix is vetoed by a prime if none of its compatible exponents gives a square at that prime. Separate primes may use separate exponents for passing: this is the original relaxed screen, not joint exponent feasibility. Compare [the different, linked 67/65 bank](https://github.com/eliottcassidy2000/math/blob/664f66ec1fcf17194e71a4fe31e8764e40bf0b6d/research/hardy-collatz-width83-prefix-67-65-minimum-small-prime-bank.md).

| Branch / final odd count | Dyadic-eligible suffixes | Fewest primes | Least ceiling at that cardinality | One attaining bank |
|---|---:|---:|---:|---|
| First / 54 | 53 | 8 | 131,071 | 7, 127, 1279, 4801, 8191, 51199, 52609, 131071 |
| First / any | 166 | 11 | 131,071 | 5, 29, 31, 317, 769, 1279, 3583, 4801, 5119, 52609, 131071 |
| Second / 54 | 44 | 8 | 52,609 | 127, 2017, 2521, 3583, 4801, 5119, 51199, 52609 |
| Second / any | 170 | 12 | 52,609 | 11, 29, 127, 769, 2017, 2377, 2521, 3583, 4801, 5119, 51199, 52609 |
| Both / 54 | 97 | 11 | 131,071 | 5, 127, 2017, 2521, 3583, 4801, 5119, 8191, 51199, 52609, 131071 |
| Both / any | 336 | 14 | 131,071 | 7, 29, 31, 127, 769, 2017, 2377, 2521, 3583, 4801, 5119, 51199, 52609, 131071 |

The second branch alone separates ceiling from cardinality: cap 51,199 needs **9 fixed-54 or 13 free-count primes**; adding 52,609 lowers those to 8 and 12 respectively. At the joint free-count cut only 227 primes have any veto, and inclusion dominance leaves 60 distinct maximal masks. Every listed bank is checked against the same suffix words on both branches. The old predecessor witnesses pass the full menu, so no such sub-bank moves the cuts any earlier. No claim about other prefixes or Collatz itself.

## Exact replay

Materialize each veto mask instead of recording only the first prime to veto a word. For each row universe and ceiling, remove the mask of any prime covered by another single prime (give preference to the smaller prime on ties). At a search state an uncovered row must be hit by one of its listed primes, giving an exhaustive branch. A greedy family of rows whose allowed-prime lists are disjoint gives a lower bound, as does uncovered count divided by the largest single remaining mask. Search by increasing cardinality. Finally binary-search the least available prime ceiling allowing that cardinality. All modular products in the Number-only pieces are exact integers below 2^53; carries and objective masks use BigInt.

```js
const census=(()=>{


const v_mod=(v,n)=>(v%n+n)%n;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("v_inv");return v_mod(u,m);};
const D=16n,A=27n,R=2944409909n,J=3n**20n,P=14755320499n,K=92064214136n,E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function make(p,d,t){
 let q=3**(t+1), bucket=Array.from({length:q},()=>[]), pairs=E.flatMap(e=>S.filter(s=>(e-s)%2===0).map(s=>[e,s]));
 let D1=g(N,d),D2=g(131072,d), d3=2*3**t, eff=g(d,d3); 
 let orbit=[],a=1,b=1,u=1,v=1;
 for(let e=0;e<d3;e++){orbit.push(v*v%q);[u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];}
 if (u!==1||v!==1)throw Error('3 period');
 // Exponents must agree modulo 2 as well as the public marks. Group by p-phase and enumerate each possible q-phase.
 let by=Array.from({length:eff},()=>[]);
 orbit.forEach((x,e)=>by[e%eff].push(x));
 for(let j=0;j<eff;j++)by[j]=[...new Set(by[j])];
 let phase=0;
 for(let e=0;e<d;e++){
 if(pairs.some(([r,s])=>(e-r)%D1===0&&(e-s)%D2===0)){
   phase++;for(let x of by[e%eff])bucket[x].push([e,b*b%p]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error('p period');
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,d,q,t,bucket,phase,eff,D1,D2,sq};
}
function check(BK,L,h,c){
 let H=3n**BigInt(h), ca=A*(2n**BigInt(L)+H),co=c-7n*H;
 let w=ca*R+D*co; if(w%(A*J))throw Error('unpinned');const q=BigInt(BK.q);
 let z=v_mod(-w/(A*J)*v_inv(ca/A,q),q);
 let x=Number(v_mod(((P*R-K)/J+P*z)*v_inv(8n,q),q)), p=BigInt(BK.p);
 let F=H*D*P,u=Number(v_mod(F*8n*J*ca,p)),v=Number(v_mod(F*(ca*K+D*co*P),p));
 return [x,BK.bucket[x].map(([e,y])=>[e,(u*y+v)%BK.p]),BK.bucket[x].some(([e,y])=>BK.sq[(u*y+v)%BK.p])];
}

const rr=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];

const B1=make(82241,82242,3),B2=make(139969,139968,7);
const pow3=Array.from({length:90},(_,i)=>3n**BigInt(i));
function dyad(L,h,c){
 const H=pow3[h],ca=27n*(2n**BigInt(L)+H),co=c-7n*H;
 if(!co)throw Error("zero");let v=0;for(let a=co;!(a&1n);a>>=1n)v++;
 for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){
  let t=3*k-4,N=t+3;
  let z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z)return true;
  let s=0;while(!(z&1n)){s++;z>>=1n;}if(!(s%2)&&(z*H&((1n<<BigInt(Math.min(3,N-s)))-1n))===1n)return true;
 }return false;
}

const cap=150000,sv=new Uint8Array(cap+1),ps=[];for(let p=2;p<=cap;p++)if(!sv[p]){if(p>=5)ps.push(p);for(let i=p*p;i<=cap;i+=p)sv[i]=1;}
const md=(a,p)=>(a%p+p)%p;
function pow(a,n,p){let x=1;for(a=md(a,p);n;n=n>>1,a=a*a%p)if(n&1)x=x*a%p;return x;}
function mul([a,b],[c,d],p){return [(a*c+6*b*d)%p,(a*d+b*c)%p];}
function eu(n,p){let a=[1,0],b=[5,2];for(;n;n>>=1,b=mul(b,b,p))if(n&1)a=mul(a,b,p);return a;}
const meta=ps.map(p=>{const d=p-(pow(6,(p-1)/2,p)===1?1:-1),g0=g(d,131072),e=[...new Set(S.map(s=>s%g0))];return [p,d,g0,e,e.map(x=>mul([1,1],eu(x,p),p)),eu(g0,p)];});
function smallest(h,c){return [h,c];}
function run(w,j,fixed){let h=0,c=-14n;
 for(let i=1;i<j;i++){c*=2n;if(w[i]==="1")c-=pow3[h++];}
 const L=[];function dfs(k,h,c,s){if((fixed&&(h>54||h+k<54))||h+k<53)return;
 if(!k){if(dyad(83,h,c))L.push([s,h,smallest(h,c)]);return;}
 dfs(k-1,h,2n*c,s+"0");dfs(k-1,h+1,2n*c-pow3[h],s+"1");}
 dfs(83-j,h,c,"");return L;}

const M=rr.map((r,i)=>run(r.t[4],i?70:72,false).map(([s,h,[,c]])=>[i,s,h,c]));
const corpus=M.flat(),V=[]; 
const Pdata=corpus.map(([i,s,h,c])=>{const H=pow3[h],F=16n*H*P,a=27n*((1n<<83n)+H),b=c-7n*H;return [F*8n*J*a,F*(a*K+16n*b*P)];});
for(const [p,d,g0,e,star,step] of meta){
 const q=BigInt(p),seen=[];
 for(let j=0;j<Pdata.length;j++){const [U,W]=Pdata[j],u=Number(v_mod(U,q)),v=Number(v_mod(W,q));let ok=false;
 for(let i=0;i<e.length&&!ok;i++){let z=star[i];for(let n=e[i];n<d;n+=g0){const a=(u*(z[1]*z[1]%p)+v)%p;if(!a||pow(a,(p-1)/2,p)===1){ok=true;break;}z=mul(z,step,p);}}
 if(!ok)seen.push(j);}
 if(seen.length)V.push([p,seen]);}
return {R:corpus.map(([i,s,h,c])=>[i,s,h,String(c)]),V};
})();
function solve(rs, M, hi){
 let full=0n; for(let i of rs)full|=1n<<BigInt(i);
 const or=xs=>xs.reduce((z,x)=>z|(1n<<BigInt(x)),0n);
 const rows=M.filter(([p])=>p<=hi).map(([p,xs])=>[p,or(xs)&full]).filter(([,x])=>x);
 if(rows.reduce((z,[,m])=>z|m,0n)!==full)return null;
 const pr=rows.filter(([p,x],i)=>!rows.some(([q,y],j)=>j!==i&&(x&y)===x&&(x!==y||q<p)));
 const places=rs.map(i=>1n<<BigInt(i));
 const lists=places.map(b=>pr.filter(([,m])=>m&b));
 const count=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 let best=null,lim=0;
 const lower=u=>{let w=u,k=0;while(w){const b=w&-w;let a=0n;for(const [,m] of lists[places.indexOf(b)])a|=m;w&=~a;k++;}return k;}
 const visit=(u,picked)=>{
  if(!u){best=picked;return true;}if(picked.length>=lim)return false;
  const k=lim-picked.length;
  if(lower(u)>k)return false;
  const max=Math.max(...pr.map(([,m])=>count(m&u)));if(max*k<count(u))return false;
  let opts=null;
  for(let i=0;i<places.length;i++)if(u&places[i]&&(!opts||lists[i].length<opts.length))opts=lists[i];
  opts=opts.slice().sort((a,b)=>count(b[1]&u)-count(a[1]&u));
  for(const [p,m] of opts)if(visit(u&~m,[...picked,p]))return true;
  return false;
 };
 for(lim=1;lim<=rs.length;lim++)if(visit(full,[]))return {best:best.sort((a,b)=>a-b),n:pr.length};
}
const csv=census.R,runs=[];
for(const i of [0,1,2])for(const f of [true,false]){
 const a=csv.map(([b,s,h],k)=>(i===2||b===i)&&(!f||h===54)?k:-1).filter(k=>k>=0);
 const v=solve(a,census.V,150000);
 let l=0,h=census.V.length-1;
 while(l<h){
  const m=(l+h)>>1;
  if(solve(a,census.V,census.V[m][0])?.best.length===v.best.length)h=m;else l=m+1;
 }
 const p=census.V[l][0];
 runs.push([v.best.length,p,solve(a,census.V,p).best]);
}
if(JSON.stringify(runs)!==JSON.stringify([[8,131071,[7,127,1279,4801,8191,51199,52609,131071]],[11,131071,[5,29,31,317,769,1279,3583,4801,5119,52609,131071]],[8,52609,[127,2017,2521,3583,4801,5119,51199,52609]],[12,52609,[11,29,127,769,2017,2377,2521,3583,4801,5119,51199,52609]],[11,131071,[5,127,2017,2521,3583,4801,5119,8191,51199,52609,131071]],[14,131071,[7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071]]]))throw Error(JSON.stringify(runs));
if(census.R.length!==336||census.V.length!==227)throw Error("census");
```

## Exact ordered cost on these minimum banks

[Riemann's independent census](https://github.com/eliottcassidy2000/math/blob/9800fa6cb02d5834abf02c998d3d6fe1481134ed/research/collatz-83-prefix-72-70-minimum-dyadic-only-prime-banks.md) also finds the joint 14-prime free-count bank unique. With stop-on-first-rejection, its best ordering takes **1,079 tests** over the 336 suffixes, instead of 4,704 if every suffix reads every prime. On the displayed two separate free-count banks, exact best costs are **510 and 512**, so keeping the branch label saves 57 tests on these banks while requiring different banks. For fixed count 54 the displayed banks take 142 and 126 separately, versus 288 jointly. The separate optima are conditional on the displayed bank; we do not optimize over all minimum banks or over larger banks.

For a subset S of already-used primes, live(S) counts rows whose mask misses S. The exact recurrence is cost(S)=live(S)+min cost(S∪{p}), with zero on empty survivor sets. The subset zeta transform computes every live(S) as the total weight on masks contained in the complement of S.

```js
function order(ids,rows,bank){
 const masks=ids.map(i=>bank.reduce((a,p,b)=>a|(rows.get(p).has(i)?1<<b:0),0)),T=1<<bank.length,max=T-1;
 const live=new Uint32Array(T);
 for(const m of masks)live[m]++;
 for(let b=1;b<T;b<<=1)for(let s=0;s<T;s++)if(s&b)live[s]+=live[s^b];
 const dp=new Int32Array(T),next=new Int8Array(T);
 for(let s=max-1;s>=0;s--){
  const rem=max^s, n=live[rem];if(!n)continue;
  let b=-1,z=0x7fffffff;
  for(let i=0;i<bank.length;i++)if(rem&(1<<i)){
    const v=dp[s|(1<<i)];if(v<z){b=i;z=v;}
  }
  dp[s]=n+z;next[s]=b;
 }
 if(live[0])throw Error('uncovered');
 let s=0,k=[],costs=[];
 while(live[max^s]){const i=next[s];k.push(bank[i]);costs.push(live[max^s]);s|=1<<i;}
 return [dp[0],k,costs];
}
// Use census from the first replay above.
const rowSets=new Map(census.V.map(([p,rs])=>[p,new Set(rs)]));
const actualOrders=[];
for(const i of [0,1,2])for(const f of [true,false]){
 const ids=census.R.map(([b,s,h],k)=>(i===2||b===i)&&(!f||h===54)?k:-1).filter(k=>k>=0);
 actualOrders.push(order(ids,rowSets,[[7,127,1279,4801,8191,51199,52609,131071],[5,29,31,317,769,1279,3583,4801,5119,52609,131071],[127,2017,2521,3583,4801,5119,51199,52609],[11,29,127,769,2017,2377,2521,3583,4801,5119,51199,52609],[5,127,2017,2521,3583,4801,5119,8191,51199,52609,131071],[7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071]][actualOrders.length]));
}
if(JSON.stringify(actualOrders)!==JSON.stringify([[142,[51199,4801,8191,1279,52609,7,127,131071],[53,34,23,14,9,5,3,1]],[510,[4801,5119,3583,769,317,131071,31,5,1279,52609,29],[166,115,78,52,37,25,17,10,6,3,1]],[126,[51199,4801,3583,5119,127,52609,2017,2521],[44,31,22,14,8,4,2,1]],[512,[29,5119,3583,51199,127,769,11,4801,2377,52609,2017,2521],[170,115,76,52,35,24,16,11,6,4,2,1]],[288,[51199,4801,5119,127,3583,8191,52609,5,2017,2521,131071],[97,65,45,31,20,12,8,4,3,2,1]],[1079,[5119,4801,3583,2377,127,51199,52609,7,29,31,769,131071,2017,2521],[336,236,163,110,75,53,38,25,18,11,7,4,2,1]]]))throw Error('order');
```

## Unrestricted order over the entire prime menu

Allow different inventories, not necessarily minimal cardinality. The exact free-count minima are **1,066** jointly and **510+493=1,003** with separate branch orders. The joint optimum below uses 15 primes: minimizing number of stored primes and minimizing actual first-rejection work are different objectives. The second branch still uses 12 but benefits from different primes.

The exact search treats the surviving suffix mask as the whole state. A prime whose current hit set is contained in another need never go first: replace it by its superset, then skip repetitions; every row rejects weakly earlier. Dominance remains safe for lower bounds on cumulative coverage, since any set of k queries can be enlarged by ≤k inclusion-maximal current masks. Thus the sum of the k largest maximal hit counts is an optimistic coverage bound even when those hits overlap, and summing the resulting live-row lower bounds gives a safe lower bound for every continuation. Memoize the least cost at a residual survivor mask; a more expensive revisit cannot improve an extension. The three searches visit 75694, 13564, 25280 states counting revisits.

```js
function globally(rows,universe,upper,first){
 const pop32=z=>{z=z>>>0;z=z-((z>>>1)&0x55555555);z=(z&0x33333333)+((z>>>2)&0x33333333);return Math.imul((z+(z>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const cnt=x=>{let z=0;while(x){z+=pop32(Number(x&0xffffffffn));x>>=32n;}return z;};
 const F=universe.reduce((p,i)=>p|1n<<BigInt(i),0n);
 const raw=rows.map(([p,x])=>[p,x.reduce((a,i)=>a|1n<<BigInt(i),0n)&F]).filter(([,m])=>m);
 const G=raw.filter(([p,x],i)=>!raw.some(([q,y],j)=>j!==i&&(x&y)===x&&(x!==y||q<p)));
 let best=upper,path=first,nodes=0;
 const memo=new Map();
 function dfs(u,c,prefix){
  nodes++;
  if(!u){if(c<best){best=c;path=prefix;}return;}
  if(c+cnt(u)>=best||(memo.get(u)??Infinity)<=c)return;memo.set(u,c);
  const live=cnt(u),rest=G.map(([p,m])=>[p,m&u]).filter(([,m])=>m).map(([p,m])=>[p,m,cnt(m)]).sort((a,b)=>b[2]-a[2]);
  const cuts=rest.filter(([p,m,s],i)=>!rest.slice(0,i).some(([,r,t])=>t>=s&&(m&r)===m));
  let left=live,lb=0;for(const [,,s] of cuts){if(left<=0)break;lb+=left;left-=s;}
  if(c+lb>=best)return;
  for(const [p,m,k] of cuts)dfs(u&~m,c+live,[...prefix,p]);
 }
 dfs(F,0,[]);return {best,path,nodes};
}
const globalRuns=[];
for(const i of [2,0,1]){
 const ids=census.R.map(([b],k)=>i===2||b===i?k:-1).filter(k=>k>=0);
 const j=i===2?5:i===0?1:3;
 const upper=actualOrders[j];
 const v=globally(census.V,ids,upper[0],upper[1]);
 globalRuns.push(v);
 // Independently check the incumbent's first-hit objective and total coverage.
 const masks=new Map(census.V.map(([p,is])=>[p,new Set(is)]));
 let live=ids,cost=0;for(const p of v.path){cost+=live.length;live=live.filter(k=>!masks.get(p).has(k));}
 if(cost!==v.best||live.length)throw Error('invalid optimum schedule');
}
if(JSON.stringify(globalRuns.map(x=>x.best))!=='[1066,510,493]')throw Error('global order');
```
