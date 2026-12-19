# Seventh-order reflected Erdős stencils: exact spans 23 and 33 at weight eight

In the #367/#935 stencil model, two disjoint multisets A and B on integer sites give order at least seven if their power sums of orders 0 through 6 agree. Here restrict to B=S−A, with the total support translated to span [0,S], and weight eight per side.

* **Repetitions allowed:** minimum span 23, unique up to exchange and translation. A=(0,3,5,11,13,16,22,22) and B=(1,1,7,10,12,18,20,23). Product(B+n)−Product(A+n)=604800(2n+23).
* **All sites distinct:** minimum span 33, unique up to exchange and translation. A=(0,5,6,13,22,23,31,32) and B=(1,2,10,11,20,27,28,33). Product(B+n)−Product(A+n)=3326400(2n+33).

Both orders are exactly seven by the nonzero gap. At reflected weight seven the first span is 102, with the established Escott solution. Newton identities exclude total per-side weight at most six even without reflection. No minimal-span assertion here extends to asymmetric stencils.

## Where the first stencil comes from

Start with [Hardy's span-16 sixth-order Eisenstein stencil](https://github.com/eliottcassidy2000/math/blob/960b14ce36fb9523e55868e0d8b9f8957afd7380/research/hardy-erdos-sixth-order-stencil-eisenstein-span-sixteen.md): in centered coordinates use +1 at −8,−5,−3,3,5,8 and −2 at −7,0,7. Multiplying by 1−z^7 raises the order by one, creates a reflected pair, and knocks out four units of positive and negative weight by overlap. Translation by +8 gives the span-23 pair. The span-33 pair was found by the replay below.

## Exact replay

Exchanging the two sides if necessary puts 0 in A. In doubled centered coordinates u=2a−S, the odd moment conditions are exactly Σu=Σu³=Σu⁵=0; all even centered moments match automatically. Remove one 0-site (u=−S), partition the remaining multiset into a list of length floor((W−1)/2) and its complement, and hash the sums of powers of the smaller list. Match the other list to (S,S³,S⁵). The disjointness check rules out opposite sites in A; in the distinct case additionally prohibit repeated positions. The endpoints ensure this is the actual span. This is exhaustive, with no symmetry assumptions beyond reflection.

```js
function find(S,W,distinct=false){
 const a=Math.floor((W-1)/2),b=W-1-a, H=new Map(), out=new Map();
 const cube=x=>x*x*x, fifth=x=>cube(x)*x*x;
 function scan(k,low,arr,p,q,r,cb){if(!k){cb(arr,p,q,r);return;}for(let i=low;i<=S;i++){if(distinct&&i===0)continue;const u=2*i-S;scan(k-1,i+(distinct?1:0),[...arr,i],p+u,q+cube(u),r+fifth(u),cb);}}
 scan(a,0,[],0,0,0,(v,p,q,r)=>{const K=[p,q,r].join(",");if(!H.has(K))H.set(K,[]);H.get(K).push(v);});
 scan(b,0,[],0,0,0,(v,p,q,r)=>{for(const u of H.get([S-p,cube(S)-q,fifth(S)-r].join(","))??[]){
  const A=[0,...u,...v].sort((x,y)=>x-y), B=new Set(A); if(distinct&&B.size!==W)continue;
  if(A.some(x=>B.has(S-x)))continue;out.set(A.join(","),A);
 }});return [...out.values()];
}
for(let S=1;S<=33;S++){
  const multiple = S<=23 ? find(S,8) : [];
  const distinct = find(S,8,true);
  if(multiple.length||distinct.length) console.log(S,{multiple,distinct});
}
```

The independent weight-seven check splits positive and negative absolute doubled coordinates, ranges over both parity alphabets, and hashes their sums of powers 1,3,5. One positive coordinate cannot balance two or more by strict superadditivity of cubing once sums agree, and vice versa. Through maximum coordinate 102 the sole pair of positive magnitude lists up to exchange is (14,26,76,100) vs (48,66,102). The half-coordinates give the [Escott example in Borwein's survey](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3).

```js
function hits(W,H,parity){const a=Math.floor(W/2),b=W-a, D=new Map(),out=new Set(),values=[];for(let j=parity?1:2;j<=H;j+=2)values.push(j);
function scan(k,i,z,p,q,r,cb){if(!k){cb(z,p,q,r);return;}for(;i<values.length;i++){let x=values[i];scan(k-1,i,[...z,x],p+x,q+x**3,r+x**5,cb);}}
for(let m=2;m<=a;m++){
 scan(m,0,[],0,0,0,(z,p,q,r)=>{let key=[p,q,r].join(",");if(!D.has(key))D.set(key,[]);D.get(key).push(z);});
 scan(W-m,0,[],0,0,0,(z,p,q,r)=>{for(const y of D.get([p,q,r].join(","))??[]){if(z.some(x=>y.includes(x)))continue;out.add([z.join(","),y.join(",")].sort().join(" | "));}}); D.clear();}
return [...out];}
console.log(hits(7,102,0),hits(7,102,1));
```

## What it buys, and what it does not

For fixed disjoint supports, the gcd of the two shifted products divides the fixed product of the absolute cross-site differences, counting multiplicity. Dividing it out leaves a primitive additive triple. **Conditional on abc**, in the span-23 case the radical of the full length-24 block is ≫_ε n^(7−ε) at every positive start. On the explicit subfamily 2n+23=3^t it is ≫_ε n^(8−ε). The linear factor in the gap explains the extra power on this sparse subfamily. The same statements hold in the span-33 case for the length-34 block, with 33 in place of 23. The stencils, uniqueness at stated spans, and product identities are unconditional. No unrestricted powerful-part bound or Erdős problem is solved.

The next separate check is the shortest asymmetric stencil of weight eight, with and without distinct sites. It cannot be inferred from this reflection census.
