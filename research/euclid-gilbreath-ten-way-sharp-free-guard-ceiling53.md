# Ten-way free phases: sharp guard ceiling 53

The [ten-way history switch](https://github.com/eliottcassidy2000/math/blob/2b52773bd117b43f8290c33a7b1f2aa1b7c62331/research/euclid-gilbreath-five-way-history-switch-ten-tapes.md) admits a [single-parameter additive prime lift](https://github.com/eliottcassidy2000/math/blob/2c68808a7570184da72fdde1276019a514a5fbef/research/euclid-gilbreath-ten-way-single-parameter-prime-lift.md). Keeping the common parameter but **dropping the additive relations among roots**, the sharp largest active guard is **53** with only the original wheel fixed. At that ceiling the sharp common guard menu size is **10**. Of the eleven primes 13 through 53, exactly **seven** may individually be removed while retaining a simultaneous certificate: 13,17,19,31,37,41,43. The other four are indispensable at this ceiling.

Every tape has 14 holes not already covered by the original wheel. At ceiling 47, addresses 1,0,11 cannot have all those holes guarded at all. At ceiling 53 the per-branch minimum counts in order 3,1,4,2,0,11,9,12,10,8 are
```
8,9,10,8,10,9,8,9,9,8
```
so a common menu of size below 10 cannot work. Deleting prime 13, for example, still permits all ten individual covers with the same remaining ten-prime menu. Here "common menu" means choices of primes, not one universal residue for each prime.

For exactness, record the possible hole masks at each prime, excluding every phase that hits a retained point. Process one prime at a time; either skip it or OR in one mask. A state holds the shortest number of primes that supplies that mask. Because a phase has no effect outside its own prime, this enumerates every possible guard bank without mixing multiple residues at one prime.

To turn the resulting rows into a single-parameter lift, choose each branch's root separately by CRT. At unused primes up to 270 use one missing class of the 35-site common envelope. Separate the ten roots by adding different multiples of the common modulus so all blocks are disjoint. All 270 retained forms are then nonzero at every prime dividing the modulus, and larger primes cannot obstruct a 270-tuple. Dickson's conjecture would give all ten complete blocks at once. This does not prove that the ceiling 53 can be achieved **with additive roots**.

## Exact guard replay

```js
const Z=(()=>{
const hist=["849291324","269493324"],core=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"],codes=[3,1,4,2,0];
const T=hist.flatMap((h,j)=>core.map((w,i)=>{let s=0;return [8*j+codes[i],[0,...Array.from("2163"+h+w,g=>s+=2*+g)]];}));
const pp=[13,17,19,23,29,31,37,41,43,47,53,59,61,67];
const V=Array.from({length:93},(_,i)=>2*i).filter(s=>[3,5,7,11].every(p=>(958+s)%p));
const O=T.map(([b,L])=>{const h=V.filter(s=>!L.includes(s));return {b, h,M:pp.map(p=>{
 let o=new Map();for(let r=0;r<p;r++){if(L.some(s=>(s+r)%p===0))continue;let v=0;h.forEach((s,j)=>{if((s+r)%p===0)v|=1<<j;});if(v)o.set(v,r);}return [...o];
})};});
function find(o,J){let D=new Map([[0,[]]]);for(let i of J){let G=new Map(D);for(let [x,L] of D)for(let [v,r] of o.M[i]){let y=x|v;if(!G.has(y)||G.get(y).length>L.length+1)G.set(y,L.concat([[pp[i],r]]));}D=G;}
 return D.get((1<<o.h.length)-1);
}
let f=[],res=[],check=[];
for(let B of [47,53]){
 let A=pp.map((p,i)=>i).filter(i=>pp[i]<=B),ans=O.map(o=>[o.b,find(o,A)]);f.push([B,ans.map(([b,w])=>[b,w?.length??0])]);
 if(B===53)for(let i of A)check.push([pp[i],O.filter(o=>!find(o,A.filter(j=>i!==j))).map(o=>o.b)]);
 if(B===53)res=ans;
}
return {f,check,res};
})();
const A=Z.f[0][1].filter(x=>!x[1]).map(x=>x[0]);
const B=Z.f[1][1].map(x=>x[1]),C=Z.check.filter(x=>!x[1].length).map(x=>x[0]);
if(String(A)!=="1,0,11"||String(B)!=="8,9,10,8,10,9,8,9,9,8"||String(C)!=="13,17,19,31,37,41,43")throw Error("frontier");
console.log(Z);
```
