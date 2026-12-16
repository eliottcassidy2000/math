# Complete-phase primorial exceptions through ten million

For the exact two-ended cap-18 lift with (L+2\le 10^7), the least locally admissible half-gap shift is the odd primorial through (L), except in these six cases. This is an exhaustive **finite** result; it does not assert completeness at all lengths.

| Flat length (L) | Phase | Exact multiplier |
|---:|---:|---:|
| 3 | 0 | 4 |
| 15 | 4 | 3 |
| 135 | 4 | 3 |
| 315 | 0 | 2 |
| 659 | 0 | 2 |
| 316767 | 4 | 2 |

For (L\le463) we use direct endpoint occupancy, not a large-prime shortcut. Above that cutoff only the prime (p=L+2) can bind, by the [two-ended hole classification](https://github.com/eliottcassidy2000/math/blob/766ce78476c6f18b6bad37d5202dacc952e2acfa/research/gilbreath-two-ended-fixed-shift-phase-exchange.md) and [corrected tariff](https://github.com/eliottcassidy2000/math/blob/639f8dcf3d3a1db06089852de682db6998a55731/research/gilbreath-complete-phase-primorial-counterexample-and-repaired-tariffs.md). The two large hits both have the odd primorial equal to (-26) modulo (p). In particular the large phase-4 factor-three trigger (P=-13\bmod p) does not fire in this range. This gives a bound on the census, not a proof that (-26) has any privileged distribution.

## One prefix product, all local destinations

Partition the ordered odd primes into small leaf blocks and give each internal node the product of its two children's moduli. A node stores the product of **all earlier primes** modulo its own modulus. For a left child just reduce this residue. For a right child reduce it and multiply by the left child's product. When the leaf is reached, update a running residue through the primes in that block. The value just before multiplying (p) gives the desired prefix product modulo (p). Thus all 332,136 eligible large boundary primes are screened without a separate sweep of earlier primes at each boundary. No square-root identity for prime products, prime independence assumption, or asymptotic heuristic enters the computation.

Three archive angles: [repunit CRT columns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) separate the destination modulus from the prefix product; [Hamilton-spine tiling fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) motivate retaining only the state needed for a particular recursive cut; [six-sheet Farey fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deck-six-sheet-all-multipliers-farey-interval.md) motivate distinguishing a finite multiplier menu from the problem of deciding when it is used.

```js
function census(N){
 const c=new Uint8Array((N>>1)+1),P=[];
 for(let p=3;p<=N;p+=2)if(!c[p>>1]){P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=2*p)c[k>>1]=1;}
 const blocks=[];
 for(let i=0;i<P.length;i+=64){let product=1n;for(let j=i;j<Math.min(P.length,i+64);j++)product*=BigInt(P[j]);blocks.push(product);}
 const tree=[blocks];while(tree.at(-1).length>1){let l=tree.at(-1),m=[];for(let j=0;j<l.length;j+=2)m.push(l[j]*(l[j+1]??1n));tree.push(m);}
 const hits=[],counts=[0,0];let sample=[];
 function go(level,index,value){
  if(level>0){const a=tree[level-1][2*index],b=tree[level-1][2*index+1]; go(level-1,2*index,value%a);if(b)go(level-1,2*index+1,(value%b)*(a%b)%b);return;}
  const i=64*index;for(let j=i;j<Math.min(P.length,i+64);j++){
   const p=P[j], x=Number(value%BigInt(p));if(p<=463&&[17,137].includes(p))sample.push([p,x]);
   if(p>463&&(p%8===1||p%8===5)){
    const ok=z=>((z%p)+p)%p===0;const phase=p%8===1?4:0;counts[phase/4]++;
    let h=phase===4?[x+11,x+26,3*x+52,x+13]:[4*x+35,x+26,x+20];
    if(h.some(ok))hits.push([p,p-2,phase,x,phase===4&&ok(x+13)?3:2,h.findIndex(ok)]);
   }
   value=(value*BigInt(p))%blocks[index];
  }
 }
 go(tree.length-1,0,1n);return {N,primes:P.length,counts,hits,sample};
}
const d=census(10000000);
if(d.primes!==664578||d.counts.join()!=="166180,165956"||
 JSON.stringify(d.hits)!=="[[661,659,0,635,2,1],[316769,316767,4,316743,2,1]]")throw Error("large boundary");
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],T=[[51,65,75,87,95],[51,65,75,87,87]], Q=[];
for(let q=3;q<500;q+=2)if(Q.every(p=>p*p>q||q%p))Q.push(q);
const small=[];
for(let L=1;L<=463;L++){
 const k=L%8===3?0:L%8===7?1:-1;if(k<0)continue;
 const X=[...H[k],...Array(L).fill(35),...T[k]],B=[];
 for(const q of Q.filter(q=>q<=X.length)){
  let p=1;for(const r of Q){if(r>L)break;p=p*r%q;}
  if(!p){if(new Set(X.map(x=>x%q)).size===q)throw Error("small-prime alphabet");}else B.push([q,p]);
 }
 let t=1;
 while(B.some(([q,p])=>new Set(X.map((x,j)=>(t*p*j+x)%q)).size===q))t++;
 if(t>1)small.push([L,k*4,t]);
}
if(JSON.stringify(small)!=="[[3,0,4],[15,4,3],[135,4,3],[315,0,2]]")throw Error("small boundary");

```