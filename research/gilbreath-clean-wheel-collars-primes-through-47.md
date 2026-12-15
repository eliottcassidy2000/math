# Permanent endpoint collars and sharp clean-wheel lengths through prime 47

This extends the [sharp all-length audit on primes 7,11,13](https://github.com/eliottcassidy2000/math/blob/283605aad07e51ee6a61720ababfbc34e6651741/research/gilbreath-clean-wheel-sharp-all-length-collars.md). Instead of guessing collar lengths, compute their greatest fixed points on the phase-state graph, by deleting states with no successor (entrance) or predecessor (exit) among the surviving states. The stopping depths are minimal for permanent viability, not just sufficient.

| p | entrance | exit | first uniform clean length |
|---:|---:|---:|---:|
| 7 | 2 | 2 | 18 |
| 11 | 3 | 4 | 17 |
| 13 | 4 | 5 | 19 |
| 17 | 3 | 4 | 17 |
| 19 | 3 | 4 | 19 |
| 23 | 3 | 4 | 17 |
| 29 | 3 | 4 | 19 |
| 31 | 3 | 4 | 18 |
| 37 | 3 | 4 | 20 |
| 41 | 3 | 4 | 19 |
| 43 | 3 | 4 | 21 |
| 47 | 3 | 4 | 21 |

In particular 13 already has exact collars (4,5), improving the sufficient (5,6); among the tested primes above 13 both collars stay at (3,4) while the minimum gluing lengths vary. At p=41, 116 destination masks still differ from the entrance/exit product at length 18; this is a count of indexed destination masks, not individual failing pairs. The first failures before the sharp cutoff have explicit witnesses in the replay.

All comparisons are exact. Reachability is an array of integer bitsets indexed by terminal state, each bit specifying the initial state. For a whole period plus one consecutive lengths it equals the product of the two fixed-point sets; applying the same one-step transition proves the tail repeats. On the collar side monotone pruning stabilizes exactly at the displayed depths and certifies arbitrary extension in each direction. This spends no information merging initial states: each bit is a separate endpoint. These finite checks do not prove a uniform cutoff as p grows, consistency across different primes, or a prime-label route.

```js

function solve(p,limit=8*p){
 const n=p*p,m=x=>(x%p+p)%p, ok=Array.from({length:n},(_,i)=>i%p!==0), bit=ok.map((v,i)=>v?1n<<BigInt(i):0n);
 const step=Array.from({length:p},(_,d)=>ok.map((v,i)=>v?Array.from(new Set([-1,1].map(s=>{const h=m((i/p|0)+s*d);return h*p+m((i%p)+h)}))).filter(j=>ok[j]):[]));
 function coll(reverse){
  let v=Array.from({length:p},()=>ok.slice());let depths=0;
  for(;;){const w=v.map((_,c)=>ok.map((good,j)=>good&&(reverse?
     [-1,1].some(s=>{const h=m((j/p|0)-s*c), a=m(j%p-(j/p|0));return v[m(c-1)][h*p+a]}):
     step[m(c+1)][j].some(t=>v[m(c+1)][t]))));
   if(w.every((q,c)=>q.every((x,i)=>x===v[c][i])))return [v,depths];
   v=w;depths++;
  }
 }
 const [F,fi]=coll(false),[B,bi]=coll(true),bad=new Array(limit+1).fill(0),wit={};
 for(let c=0;c<p;c++){
  const wanted=F[c].reduce((x,v,i)=>x|(v?bit[i]:0n),0n);
  let A=bit.slice();
  for(let L=1;L<=limit;L++){
   const d=m(c+L),Q=Array(n).fill(0n);
   for(let i=0;i<n;i++)if(A[i])for(const j of step[d][i])Q[j]|=A[i];
   A=Q;
   for(let j=0;j<n;j++){
    const target=B[d][j]?wanted:0n;if(target===A[j])continue;
    bad[L]++;
    if(!wit[L]){const q=target^A[j],i=(q&-q).toString(2).length-1;wit[L]=[c,i/p|0,i%p,j/p|0,j%p,Boolean(target&(q&-q))]}
   }
  }
 }
 const L=bad.findIndex((v,i)=>i>0&&!v);if(L<0)return [p,fi,bi,null,bad.slice(-p)];
 if(bad.slice(L,L+p+1).some(Boolean)||L+p>limit)throw Error("unverified periodic band");
 return [p,fi,bi,L,bad[L-1],wit[L-1],F.flat().filter(Boolean).length,B.flat().filter(Boolean).length];
}

console.log([7,11,13,17,19,23,29,31,37,41,43,47].map(p=>solve(p,4*p)));
```
