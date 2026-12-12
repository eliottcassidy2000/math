# The next three nonconsecutive rungs: distinct-base minimax certificates

**Finite-exact.** With pairwise distinct positive integer bases, compare d summands with d−1 summands, all at exponent d. The smallest possible largest base for degrees 6, 7, 8 is respectively **18, 22, 25**. The exact witnesses are:

- d=6: (2,6,7,9,16,17) versus (1,10,11,13,18), common power sum 41,610,595.
- d=7: (6,10,12,15,17,18,20) versus (2,5,7,9,11,22), common power sum 2,519,529,824.
- d=8: (2,5,9,11,15,16,22,24) versus (1,6,7,14,17,18,25), common power sum 172,066,842,116.

Each is primitive (gcd one) as a tuple. Rescaling gives infinite nonprimitive rays; this does not claim infinite primitive families at these three degrees or an all-degree construction with these short side sizes. The [power-moment staircase note](https://github.com/eliottcassidy2000/math/commit/169326e81ddcf057a33df464bb6020c91934afd2) distinguishes these sparse identities from the entirely obstructed touching progression.

**Certificate design.** For each candidate maximum N, enumerate the (d−1)-subsets of [1,N] by their exact power sum. For each d-subset compare only the matching sum bucket and demand disjointness using its mask. These are all possible boards up to permutations of terms, so rejection at N−1 excludes every smaller maximum. All search sums in this replay are exact integer Numbers (below 2^53), and independently recheck each accepted identity with BigInt. The search is monotone in N.

```js
function search(d,N){
 const p=Array.from({length:N+1},(_,i)=>i**d);const M=new Map();
 const go=(x,a,s,mask)=>{if(a.length===d-1){let b=M.get(s);if(!b)M.set(s,[mask]);else b.push(mask);return;}
 for(let y=x;y<=N-d+2+a.length;y++)go(y+1,a.concat(y),s+p[y],mask|(1<<y));};
 go(1,[],0,0);const read=m=>p.map((_,i)=>i).filter(i=>m&(1<<i));
 const f=(x,a,s,mask)=>{if(a.length===d){const b=M.get(s)?.find(v=>!(v&mask));if(b)return [a,read(b),s];return;}
 for(let y=x;y<=N-d+1+a.length;y++){const z=f(y+1,a.concat(y),s+p[y],mask|(1<<y));if(z)return z;}};
 return f(1,[],0,0);
}
for(const [d,max] of [[6,23],[7,22],[8,27]]){
 let l=2*d-2,h=max;while(l+1<h){const m=(l+h)>>1;if(search(d,m))h=m;else l=m;}
 const z=search(d,h);if(!z||search(d,h-1))throw Error("min");
 if(z[0].reduce((s,x)=>s+BigInt(x)**BigInt(d),0n)!==z[1].reduce((s,x)=>s+BigInt(x)**BigInt(d),0n))throw Error("identity");
 console.log(d,h,z);
}
```
