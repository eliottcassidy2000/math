# An orbit-half bound for marked tournament amplifiers

[Shannon's eleven-slot Paley amplifier](https://github.com/eliottcassidy2000/math/commit/1f3c439aa6ed831386df5829279a7efcbe740022) uses two different five-mark orbits with the same four-mark deletion deck under a skeleton symmetry group. [Fermat's seven-slot amplifier](https://github.com/eliottcassidy2000/math/commit/905b77658a9f6a16eab8c266360d1c1c52030ec4) uses a three-mark collision and gets an additional constant delay. Here is a bound on the multiplicative part of that method, without assuming Paley symmetry.

**Result.** For any automorphism subgroup of an \(n\)-vertex tournament, two distinct \(k\)-mark orbits with equal \((k-1)\)-mark deletion decks must put *strictly fewer than half the points* in every vertex orbit. In particular \(k\le(n-1)/2\) for odd \(n\), and \(k\le(n-2)/2\) for even \(n\). Eleven is the **smallest skeleton** reaching the exponent \(\log_ {11} 5\) by this orbit-deck method, and no skeleton through order twelve beats it. This does not bound cancellation methods that do not require the entire orbit deck to agree.

## The mixed present/absent read

Let \(G\) act on the skeleton and write \(O_j\) for its vertex orbits. Equal deletion decks imply equal orbit counts for every proper submark size \(b<k\): take the \(b\)-subset deck of each deletion card, then divide the counts by \(k-b\). Equivalently, for every fixed \(Y\) of size below \(k\), a uniformly translated first mark set \(gS\) and second mark set \(gT\) have the same probability of containing \(Y\).

For \(k\ge2\), the one-mark counts give a shared profile \(k_j=|S\cap O_j|=|T\cap O_j|\). In each orbit certify the target \(S\) by specifying either *all its present positions* or *all its absent positions*, whichever is fewer. Within the fixed profile, the conjunction identifies \(S\) uniquely. In indicator coordinates it is a multilinear product of degree
\[
 d=\sum_j \min(k_j,|O_j|-k_j),
\]
with factors \(x_i\) at required presences and \(1-x_i\) at required absences. If \(d<k\), expansion expresses its mean using only the common proper-subset reads. But that mean is positive on the \(S\)-orbit and zero on the disjoint \(T\)-orbit. Therefore \(d=k\), which implies \(k_j\le |O_j|/2\) for every orbit.

A tournament automorphism group has odd order: a nontrivial involution would transpose vertices and reverse their connecting edge, and an even finite group must have a nontrivial involution by pairing elements with their inverses. Consequently every \(O_j\) has odd size and the half inequalities are strict. Summation gives \(2k\le n-\#\{O_j\}\). If \(n\) is even there are at least two vertex orbits, which explains the extra loss. The case \(k=1\) has no multiplicative amplification and is not covered by the profile argument.

For \(n<11\), the largest permitted \(\log_n k\) is \(\log_9 4\), below the eleven-slot value. At \(n=12\) at most five marks are permitted. Larger skeletons are not ruled out.

## Exact Paley comparison

For the affine-square action on prime Paley skeletons of orders 7, 11, 19 and 23, the largest size of an orbit-deck collision is respectively 3, 5, 3 and 5. These are *orbit collisions*, not assertions that every pair found has two different induced tournaments. The bound above makes it sufficient to scan marks of size at most \((p-1)/2\).

The replay generates each orbit from cyclic translation and one generator of square dilations, and gives it the least binary-mask label. Group deletion cards by these labels; the key is the sorted list including repetitions. In output, the collision count records the number of orbits beyond the first in each repeated deck, not the number of unordered pairs.

~~~js
function pal(p){
 const V=(1<<p)-1;
 const sq=[...new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p))].sort((a,b)=>a-b);
 let a=sq.find(x=>{let L=new Set(),y=1;while(!L.has(y)){L.add(y);y=y*x%p;}return L.size===sq.length;})??1;
 const P=Array.from({length:Math.ceil(p/8)},(_,j)=>{
   const B=new Uint32Array(256);
   for(let x=1;x<256;x++){let b=(x&-x),i=8*j+31-Math.clz32(b);B[x]=B[x^b]|(i<p?1<<(i*a%p):0);}
   return B;
 });
 const dil=x=>{let z=0;for(let j=0;j<P.length;j++,x>>>=8)z|=P[j][x&255];return z};
 const tag=new Uint32Array(V+1);
 const decks=Array.from({length:(p-1)/2+1},()=>new Map()),ans=[],stats=Array(decks.length).fill(0);
 const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 for(let s=0;s<=V;s++)if(!tag[s]){
  // Process all orbits (smaller deleted masks already have labels).
  let D=[s];tag[s]=s+1;
  for(let i=0;i<D.length;i++){const x=D[i];for(const y of [((x<<1)&V)|(x>>>(p-1)),dil(x)])if(!tag[y]){tag[y]=s+1;D.push(y);}}
  const k=pc(s);if(k>=decks.length)continue;
  stats[k]++;
  const d=[];for(let x=s;x;x&=x-1)d.push(tag[s^(x&-x)]-1);
  const key=d.sort((a,b)=>a-b).join(",");
  const l=decks[k].get(key)??[];
  if(l.length)ans.push([k,l[0],s]);
  l.push(s);decks[k].set(key,l);
 }
 return [p,stats,ans.length,ans.slice(-40)];
}
console.log(JSON.stringify([7,11,19,23].map(pal)));
~~~
