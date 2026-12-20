# All optimal cutoff panels for the exact row‑110 seed

[Shannon's two sufficient panels](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) and [Gauss's absolute lower bounds](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md) give the two Pareto points: nine tests with largest 1409 or ten with largest 1223. Here are **all** panels at those points, with each remaining candidate checked on the unrestricted linked wheel. No exact gap or interior/final prime positions are needed.

* **Nine tests, maximum 1409: exactly two panels.** Keep {3,5,13,43,47,67,1223,1409}, and choose either **761 or 1237**.
* **Ten tests, maximum 1223: exactly four panels.** Keep {3,5,13,47,67,71,761,1223}, and append one of **{7,17}, {17,43}, {43,101}, {43,1171}**.

Thus a single optimum panel is not a unique explanation of the seed. The different panels preserve distinctly sized sets of raw tapes.

## Necessity from named false completions

Scan the true prefix for edits at two raw indices at most 12 apart, with opposite parity-preserving changes ±2 allowed by the original bands. Discard lists with more than eight rejecting primes; this only drops necessary constraints and is not assumed harmless for sufficiency. For each surviving candidate, compute whether it breaks the wall or changes an integer at row 110. Its complete rejection list comes from factoring the altered prime positions. No primality or consecutiveness restriction is imposed on false tapes beyond the observations being tested. In the cap-1409 case the independent minimal obligations are:

* Forced: 3, 5, 13, 1223.
* One from {19,67} and one from {67,317}; a single slot forces 67.
* One from {761,1237}.
* One from {47,179,239} and one from {47,83,113,587}; a single slot forces 47.
* Meet {17,43}, {7,43}, {71,1409}, {17,101,1171,1409}; two slots force {43,1409}.

The groups use disjoint prime sets. Together those costs total nine, forcing exactly the first pair of panels. At cap 1223, 71 and 761 are forced as well, and the last group becomes {17,43}, {7,43}, {17,101,1171}; the four two-slot choices give the second list. The scan also gives an independent nine-disjoint-list lower bound with no cap, and a ten-disjoint-list lower bound below 1409. These are lower bounds for the full seed because a single false tape already obstructs it. They do not assume every other alternative consists of two edits.

## Sufficiency and raw ambiguity

Use Shannon's exact pointwise decision diagram, not the two-edit simplification. The two original panels have Shannon's replay. I tested the four other candidates with the same linked semantics: all row-110 outputs are constant, the earlier wall passes, and row 112 is binary. Separately, a layered-path count and maximum-deviation pass gives:

| panel choice | log₂ number of compatible raw tapes | largest raw Hamming distance from the actual tape |
|---|---:|---:|
| nine +761 | 35162.176 | 56512 |
| nine +1237 | 35181.736 | 56536 |
| ten +{7,17} | 24679.445 | 42234 |
| ten +{17,43} | 31010.425 | 50826 |
| ten +{43,101} | 33779.018 | 54604 |
| ten +{43,1171} | 34305.514 | 55374 |

Every panel also forces the same last candidate prime, 3,681,151, without looking it up or providing it to the decision diagram. The path counts are exact integers before taking the logarithm. The reference prime tape is used for the Hamming comparison, not as an extra observation in the seed proof.

## Replays

The first replay finds named two-edit rejection lists; the second enumerates their minimum cut panels at the two cutoffs. The full sufficiency replay implements Shannon's exact diagram on the four additional panels. The last replay counts linked tapes and evaluates the maximizing path distance for all six.

```js
console.log((()=>{const N=262144,D=110,M=3700000,C=new Uint16Array(M),P=[];
for(let p=2;p*p<M;p++)if(!C[p])for(let j=p*p;j<M;j+=p)if(!C[j])C[j]=p;
for(let p=2;p<M&&P.length<N+2;p++)if(!C[p])P.push(p);
const R=[Uint8Array.from({length:N},(_,j)=>(P[j+2]-P[j+1])/2)],v=new Uint8Array(D+16),w=v.slice();
for(let t=1;t<=D;t++){let l=R[t-1],r=new Uint8Array(l.length-1);for(let i=0;i<r.length;i++)r[i]=Math.abs(l[i]-l[i+1]);R.push(r);}
const f=Int8Array.from(R[0],x=>x<3?0:(x-3)&2?-2:2);
function fact(n){const out=[];if(!C[n])return out;let a=n;while(C[a]){let p=C[a];out.push(p);do{a/=p;}while(a%p===0);}if(a>1)out.push(a);return out;}
const pools=[Array.from({length:N},(_,j)=>fact(P[j+2]-4)),Array.from({length:N},(_,j)=>fact(P[j+2]+4))];
function bad(i,j){let a=i,b=j;for(let z=i;z<=j;z++)v[z-i]=R[0][z]+(z===i?f[i]:z===j?f[j]:0);
 if(i===0&&v[0]>1)return 0;
 for(let t=1;t<=D;t++){let old=R[t-1],ref=R[t],l=Math.max(0,a-1),r=Math.min(b,ref.length-1),lo=N,hi=-1;
  for(let k=l;k<=r;k++){let x=k>=a&&k<=b?v[k-a]:old[k],y=k+1>=a&&k+1<=b?v[k+1-a]:old[k+1],z=Math.abs(x-y);w[k-l]=z;if((!k&&z>1)||(t===D&&z!==ref[k]))return t;if(z!==ref[k]){lo=Math.min(lo,k);hi=k;}}
 if(hi<0)return -1;for(let k=lo;k<=hi;k++)v[k-lo]=w[k-l];a=lo;b=hi;}
 return -1;}
const bank=new Map(), stats={}, all=[];
for(let i=0;i<N;i++)if(f[i]){let F=new Set();const A=pools[+(f[i]>0)];for(let j=i+1;j<N&&j-i<=12;j++){
 for(let p of A[j-1])F.add(p);if(F.size>8)break;if(f[j]!==-f[i])continue;
 const t=bad(i,j);if(t<0)continue;
 const key=[...F].sort((a,b)=>a-b).join(",");if(!bank.has(key))bank.set(key,{i,j,t,F:[...F]});stats[F.size]=(stats[F.size]??0)+1;
 }}
const B=[...bank.values()].sort((a,b)=>a.F.length-b.F.length),mini=[];
for(let a of B){if(mini.some(b=>b.F.every(x=>a.F.includes(x))))continue;mini.push(a);}
const S=new Set(),pack=[];for(let a of mini){if(a.F.some(x=>S.has(x)))continue;pack.push(a);for(let x of a.F)S.add(x);}
return {stats,unique:B.length,mini,pack,actual:P.at(-1)};
})());
console.log((()=>{const R=[{"i":141721,"j":141722,"t":110,"F":[5,75821]},{"i":149680,"j":149681,"t":110,"F":[13,154667]},{"i":149684,"j":149685,"t":110,"F":[3,74471]},{"i":224658,"j":224659,"t":110,"F":[1223,2549]},{"i":224668,"j":224669,"t":110,"F":[3,1039169]},{"i":224669,"j":224670,"t":110,"F":[3,346391]},{"i":141716,"j":141717,"t":110,"F":[17,43,2593]},{"i":141718,"j":141719,"t":110,"F":[19,67,1489]},{"i":149683,"j":149684,"t":110,"F":[47,179,239]},{"i":149692,"j":149693,"t":110,"F":[3,71,1049]},{"i":224632,"j":224633,"t":110,"F":[3,401,2591]},{"i":224661,"j":224662,"t":110,"F":[7,43,10357]},{"i":149678,"j":149680,"t":110,"F":[1409,1427,71,28319]},{"i":149685,"j":149687,"t":110,"F":[317,6343,67,30011]},{"i":202315,"j":202317,"t":110,"F":[1237,2251,761,3659]},{"i":224662,"j":224663,"t":110,"F":[3,7,29,5119]},{"i":106287,"j":106290,"t":110,"F":[3,154291,11,41,3079]},{"i":141722,"j":141724,"t":110,"F":[3,631843,5,19,739]},{"i":149677,"j":149679,"t":110,"F":[17,101,1171,1409,1427]},{"i":224670,"j":224672,"t":110,"F":[47,113,587,83,37561]},{"i":224656,"j":224658,"t":110,"F":[3,7,49481,5,19,6563]},{"i":224659,"j":224661,"t":110,"F":[3,269,3863,5,11,56681]},{"i":104060,"j":104062,"t":110,"F":[13,139,751,3,11,17,41,59]},{"i":104066,"j":104071,"t":110,"F":[3,452393,19,61,1171,37,12227,452443]},{"i":224663,"j":224666,"t":110,"F":[5,124699,3,11,17,5557,97,3571]}];function get(cap,n){
 const G=R.map(x=>x.F.filter(p=>p<=cap));let out=new Map;
 function rec(A,S){if(!A.length){if(S.length===n){let x=S.slice().sort((a,b)=>a-b);out.set(x.join(),x);}return;}
 if(S.length>=n)return;A.sort((a,b)=>a.length-b.length);
 for(let p of A[0])rec(A.filter(z=>!z.includes(p)),[...S,p]);}
 rec(G,[]); return [...out.values()];}
 return {ten:get(1223,10),nine:get(1409,9),below:get(1408,9)};
})());
```

```js
console.log((()=>{function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}


function addWheel(Q,D=110){
 const {raw,lo,hi}=fixture(),N=raw.length,M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 const nodes=Array.from({length:256},()=>null),map=new Map(),arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3000000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0;
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);if(t===D||t%30===0)notify([Q.length,t,non,nodes.length,pairs,max]);}
 if(t===D+2)break;memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,blocks:blocks.length,stats,first:blocks[0].a,nodes:nodes.length,pairs};
}

const trials=[[3,5,13,43,47,67,1223,1237,1409],[3,5,13,17,43,47,67,71,761,1223],[3,5,13,43,47,67,71,101,761,1223],[3,5,13,43,47,67,71,761,1171,1223]]; let out=[];for(const Q of trials){let v=addWheel(Q);out.push({Q,blocks:v.blocks,stats:v.stats.slice(-3),nodes:v.nodes,pairs:v.pairs});}return out;})());
```

```js
console.log((()=>{const N=262144,M=3700000,C=new Uint8Array(M),P=[];for(let p=2;p<M&&P.length<N+2;p++)if(!C[p]){P.push(p);if(p*p<M)for(let j=p*p;j<M;j+=p)C[j]=1;}const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),Npos=3+2*raw.reduce((a,x)=>a+x+2,0)+10;
function run(Q){const allow=new Uint8Array(Npos).fill(1);for(const p of Q)for(let u=2*p;u<Npos;u+=p)allow[u]=0;
 let M=new Map([[3,[1n,0]]]),width=1;
 for(const x of raw){let l=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1),h=l+2*(x>=3),V=new Map;for(const [p,[n,r]] of M)for(let k=l;k<=h;k+=2){let q=p+2*k;if(!allow[q])continue;let z=V.get(q)??[0n,0];z[0]+=n;z[1]=Math.max(z[1],r+(k!==x));V.set(q,z);}M=V;width=Math.max(width,M.size);}
 const n=[...M.values()].reduce((s,a)=>s+a[0],0n),b=n.toString(2);return {Q,width,terminal:[...M.keys()],entropy:Math.log2(parseInt(b.slice(0,50),2))+b.length-50,maxEdits:Math.max(...[...M.values()].map(x=>x[1]))};
}return [[3,5,13,43,47,67,1223,1237,1409],[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223],[3,5,13,17,43,47,67,71,761,1223],[3,5,13,43,47,67,71,101,761,1223],[3,5,13,43,47,67,71,761,1171,1223]].map(run);
})());
```

The classification is finite, on this prefix and these observation rules. It does not minimize the number of tests for longer prefixes or prove infinite renewal.
