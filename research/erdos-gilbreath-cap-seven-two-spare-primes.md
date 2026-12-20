# Two spare primes, not one, remove the cap-seven phase lock

Keep the eleven odd primes through 37 and the 96 full guard endpoints from the [cap-seven nine-run census](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md). Allow every step to change the residue at just one prime, require that all marks stay safe, and never expose an unmarked hole. Supplement the wheel by freely chosen odd primes greater than 37, with each extra prime free to start and end on any mark-safe residue. The exact minimum number of extra primes needed to connect all the original guards is **two**. Any two distinct primes greater than 55 work.

[Hadamard independently obtained the two-prime threshold](https://github.com/eliottcassidy2000/math/blob/b5caa463040a11287c53f4fc5dd9681b99758a88/research/hadamard-gilbreath-cap-seven-two-spare-prime-reconfiguration.md).

## One prime is not enough

For added primes 41, 43, 47, 53, 59, enumerate all paths with full coverage throughout, starting at the original 96 guards with the helper at a fixed mark-safe reference residue. The counts of original endpoints in the respective components are:

| Helper | Original endpoints in each component |
|---|---|
| 41 | 54, 28, 5, 4, 3, 2 |
| 43, 47, 53, 59 | 54, 28, 7, 5, 2 |

At a full original guard the helper phase can change freely, so any mark-safe reference suffices. For 41, 43, 47, and 53 there is no idle residue: the even offsets fill every residue class. For primes at least 59, an idle residue exists because there are only 56 site offsets.

For every p>55, all the even offsets in [0,110] are distinct mod p: a nonzero even multiple of odd p is at least 2p>110. Therefore an allowed helper row is one named hole or the empty set. Every such row exists, and any extra empty rows are interchangeable and connected by a single helper edit at any place where they are allowed. Quotienting these redundant rows reduces every larger single-helper graph to the same graph as for 59. It follows that no single added prime works, even without a bound on its size.

## Two suffice by a buffer construction

Use the [one-hole paths](https://github.com/eliottcassidy2000/math/blob/ebf4f4d380cb667e32443563455095759b83bbff/research/erdos-gilbreath-cap-seven-one-hole-reconfiguration.md) connecting the 96 full guards. At any intermediate state, assign one helper to whatever hole the original bank misses. Before changing a prime in that original bank, use the idle helper to guard the next hole if it is different. Then change the original prime and release the helper that is no longer needed. At most one helper is active between simulated steps. All these helper assignments exist because the two added primes are greater than 55. No intermediate state exposes a hole. The proof uses the named offsets rather than treating the one-hole budget as an anonymous tally.

Append this to the [guard census](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md) to replay the single-helper lower bound:

~~~js
function helper(data,marks,holes,p){
 const ps=data[0][2].map(v=>v[0]).concat(p), U=(1n<<BigInt(holes.length))-1n;
 const B=ps.map(q=>new Map(Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)])));
 const roots=data.map(x=>x[2].map(v=>v[1]).concat(B.at(-1).keys().next().value));
 const key=s=>String.fromCharCode(...s), idx=new Set(),rs=new Set(roots.map(key)), stats=[];
 for(const root of roots){if(idx.has(key(root)))continue;const Q=[root];idx.add(key(root));let guards=0;
 for(let i=0;i<Q.length;i++){
 const s=Q[i],M=s.map((v,j)=>B[j].get(v));guards+=rs.has(key(s));
 const L=[0n],R=[0n];for(let j=0;j<ps.length;j++){L.push(L.at(-1)|M[j]);R.push(R.at(-1)|M[ps.length-1-j]);}
 for(let j=0;j<ps.length;j++){
 const left=U&~(L[j]|R[ps.length-j-1]);
 for(const [v,m] of B[j])if((left&~m)===0n&&v!==s[j]){
 const x=s.with(j,v),k=key(x);if(!idx.has(k)){idx.add(k);Q.push(x);}
 }}}
 stats.push([guards,Q.length]);}
 return stats.sort((a,b)=>b[0]-a[0]);
}
const D=[...phases].map(([n,s])=>[String(n),"",s]);
for(const q of [41,43,47,53,59]){const got=helper(D,r.marks,r.holes,q).map(([g])=>g).join(",");if(got!==(q===41?"54,28,5,4,3,2":"54,28,7,5,2"))throw Error(q+":"+got);console.log(q,got);}
~~~

This is a statement about CRT phase paths, not about the primality of starts along them.

## The smallest pair already works

The two smallest admissible extra primes, **41 and 43**, also connect all 96 original guards with no temporary hole. The component containing their reference states has **749,437** full-cover vertices. This shows that the minimum possible largest extra prime is **43**, and the least possible product of the two extra primes is **1,763**. Unlike the buffer construction at primes above 55, this smaller pair can cover two holes in one residue and has no idle phase, so the claim uses enumeration, not the singleton argument.

Append to the preceding replay:

~~~js
function pairHelper(data,marks,holes,p){
 const ps=data[0][2].map(v=>v[0]).concat(p), U=(1n<<BigInt(holes.length))-1n;
 const B=ps.map(q=>new Map(Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)])));
 const roots=data.map(x=>x[2].map(v=>v[1]).concat(B.slice(-p.length).map(b=>b.keys().next().value)));
 const key=s=>String.fromCharCode(...s), idx=new Set(),rs=new Set(roots.map(key)), stats=[];
 for(const root of roots){if(idx.has(key(root)))continue;const Q=[root];idx.add(key(root));let guards=0;
 for(let i=0;i<Q.length;i++){
 const s=Q[i],M=s.map((v,j)=>B[j].get(v));guards+=rs.has(key(s));
 const L=[0n],R=[0n];for(let j=0;j<ps.length;j++){L.push(L.at(-1)|M[j]);R.push(R.at(-1)|M[ps.length-1-j]);}
 for(let j=0;j<ps.length;j++){
 const left=U&~(L[j]|R[ps.length-j-1]);
 for(const [v,m] of B[j])if((left&~m)===0n&&v!==s[j]){
 const x=s.with(j,v),k=key(x);if(!idx.has(k)){idx.add(k);Q.push(x);}
 }}}
 stats.push([guards,Q.length]);}
 return stats.sort((a,b)=>b[0]-a[0]);
}
const pair=pairHelper(D,r.marks,r.holes,[41,43]);
if(JSON.stringify(pair)!=="[[96,749437]]")throw Error(JSON.stringify(pair));
console.log(pair);
~~~
