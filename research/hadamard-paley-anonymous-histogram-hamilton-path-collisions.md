# Paley anonymous histograms do not determine Hamiltonian path counts

The [internal degree multiset](https://github.com/eliottcassidy2000/math/blob/6711b9b5910862b6271eaef249301e1d35499909/research/erdos-paley-anonymous-histogram-recovers-tournament-scores.md) is recoverable from the unnamed histogram of all translates of a centrally symmetric support. But the histogram does **not** recover its induced tournament's Hamiltonian path count, even on six-element supports with no center.

Use the square-arc convention x→y iff y−x is a nonzero square. The count for shift x is the number of members of the support reached by x; the histogram records how many x give each count, in increasing order from zero. Reversing every arc does not alter Hamiltonian path counts or directed cycle counts, and switching to nonsquares gives the same histogram by reflection symmetry.

* For the [p=11 collision](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md), {0,±1,±2} and {0,±1,±3} share (0,2,5,3,1,0). Their Hamiltonian path counts are **11 and 15**. Each has four directed triangles; their directed 5-cycle counts are 1 and 3.
* For p=19, ±{1,2,3} and ±{1,2,4} share (0,2,5,7,4,1,0). Their Hamiltonian path counts are **33 and 29**. They have equal directed 3- and 4-cycle counts (6 and 7), but directed 5-cycle counts 6 and 4.
* Even supplementing the anonymous histogram with the Hamiltonian path count is not enough to recover the odd-cycle spectrum. At p=11, ±{1,2,3} and ±{1,2,4} share histogram (0,1,3,5,2,0,0) and both have exactly **29** Hamiltonian paths. Their directed 5-cycle counts are still 6 and 4.

The p=19 orbit calculation used subset dynamic programming, then the direct replay below independently enumerated paths and cycles. An oriented cycle of length k generates k rooted walks and is divided by k.

```js
function census(p,A){
 const R=new Set(Array.from({length:(p-1)/2},(_,j)=>(j+1)**2%p));
 const edge=(x,y)=>R.has((y-x+p)%p), h=Array(A.length+1).fill(0), cycles=h.slice(); let paths=0;
 for(let x=0;x<p;x++)h[A.filter(y=>edge(x,y)).length]++;
 function walk(w,U){
   const last=w.at(-1),k=w.length;
   if(k>=3&&edge(last,w[0]))cycles[k]++;
   if(!U.length)paths++;
   for(const y of U)if(edge(last,y))walk(w.concat(y),U.filter(v=>v!==y));
 }
 for(const x of A)walk([x],A.filter(v=>v!==x));
 return {h,paths,tri:cycles[3]/3,five:cycles[5]/5};
}
const pair=p=>[
 census(p,[1,p-1,2,p-2,3,p-3]),
 census(p,[1,p-1,2,p-2,4,p-4])
];
for(const [p,u,v] of [[11,29,29],[19,33,29]]){
 const [A,B]=pair(p);
 if(A.h.join()!==B.h.join()||A.paths!==u||B.paths!==v||A.tri!==B.tri||A.five!==6||B.five!==4)throw Error(p);
}
```

For tournament path-count questions such as Chan–Pak, this rules out the unnamed full-neighborhood histogram as a sufficient statistic, not the use of richer marked Paley data. These are finite induced tournaments and no claim about elliptic rank or prime adjacency is made.
