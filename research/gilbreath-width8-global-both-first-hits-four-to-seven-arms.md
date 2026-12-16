# Width eight with both first hits: six arms can be strictly cheaper than five

This computes exact global minimum heights of irredundant wheel obstructions on the shared width-eight alternating/full stem with letters (1,5). Following [Erdős's first-seam correction](https://github.com/eliottcassidy2000/math/blob/170ef722dcb1eab58bbfd0f658b3e86e82dd47ad/research/gilbreath-full-only-wheel-heights-with-both-first-hits.md) and [Kaczynski's global triple](https://github.com/eliottcassidy2000/math/blob/767ae3a0c28c9b64d298ba7b5dcc70a91c268a7f/research/gilbreath-width8-global-triple-wheel-height-first-hit-cost.md), require both first hits, every proper subfamily admissible at every prime, and at least one prime obstructing the entire family. No obstruction prime is preselected. A family has height equal to its largest physical gap.

| Arms | Either mask | Alternating only | Full only |
|---:|---:|---:|---:|
| 3 (previous) | 4,970 | 4,970 | 16,170 |
| 4 | 7,490 at 19 | 9,650 at 29 | 30,030 at 23 or 31 (previous) |
| 5 | 13,650 at 29 | 18,890 at 29 | 57,330 at 29 |
| 6 | **13,010 at 37** | **13,010 at 37** | 77,910 at 31 |
| 7 | 30,170 at 29 | not priced here | 138,600 at 37 |

The unique unrestricted six-arm optimum has C=10, K=40 and all six next masks alternating, at letters (19,52,82,187,292,325). The five-arm minimum uses both masks at letters (26,208,257,292,341) on that same stem. Thus adding a required indispensable arm can *lower* the optimal height, by 640 here. The reason no deletion argument enforces monotonicity is that every deletion from the optimum is required to stop obstructing all wheels. The cheapest five and six obstruction wheels are also different. The attached replay records every optimizing letter set and obstructing prime. At the five- and six-arm optima there is a prefix hole hit by exactly two branches, so Heraclitus's [omission-Smith criterion](https://github.com/eliottcassidy2000/math/blob/ab1ce8c7d4ff9d00d32727aef021640df5eab05c/research/heraclitus_gilbreath_width8_exact_sparse_wheels_and_pattern_realization.md) makes the omission lattice saturated in both examples.

## Why the search is finite and exhaustive

Write F=C+5K and G=C+tK. F must be divisible by 210 or the nine middle addresses fill a wheel at 2,3,5 or 7. Modulo 5 the four first pairs have five endpoints progressing by K, so 5 must divide K; evenness gives 10|K. The unit ternary constraint is K nonzero mod 3; since 3|F, C is congruent to K. The first-hit inequalities give 0<C<3K and G>2F, hence F/8<K<F/5 and t>=6+floor(F/K). The letter modulo 3 fixes the mask, with 1 alternating and 2 full. These inequalities finitely bound F,K,t below any displayed witness. A full union contains at most 17+8n addresses, so all primes through that number suffice for every test. If K=0 mod the designated prime, C and F agree there and all letters have the same trace, so no obstruction with two or more indispensable branches can occur.

At each search node keep the common omitted set at every wheel and all its single-branch deletion variants. Empty proper-subfamily omission sets can never be repaired by adding branches. A branch at the designated wheel needs its own private hit by minimality; at a partial node the private-hit set can only shrink. The suffix intersection records holes impossible to close with any remaining branches. These two exact prunes change speed, not the solution set. The omission masks for both modes are built in a single coordinate frame. This is a synthetic-wheel result, not prime occurrence.

## Replay

Node.js, no dependencies. Prints the minima after testing every cap and all wheels. The 7-arm full case is longest.
```js

function primesTo(N){return Array.from({length:N-1},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});}
function global(n,H,mode){
 const P=primesTo(17+8*n),Bits=P.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 let best=H,sol=[];
 for(let F=210;2*F<best;F+=210) for(let K=10*(Math.floor(F/80)+1);5*K<F;K+=10){
  if(K%3===0)continue;
  const C=F-5*K, Q=P.map((p,k)=>{
   const bit=Bits[k], all=(1n<<BigInt(p))-1n;
   let x=0,v=1n;
   for(let i=0;i<16;i++){x=(x+(i<8?(i&1?C:C+K):F))%p;v|=bit[x];}
   return {x,h:all^v};
  });
  if(Q.some(z=>!z.h))continue;
  const A=[];
  for(let t=6+Math.floor(F/K);C+t*K<=best;t++) if(t%3!==0&&(mode==='any'||(mode==='full'?t%3===2:t%3===1))){
   const G=C+t*K;
   const o=P.map((p,k)=>{let {x,h}=Q[k];for(let j=1;j<=8;j++){let y=x+(t%3===2?j*G:j*C+Math.ceil(j/2)*t*K);h&=~Bits[k][y%p];}return h;});
   if(o.every(Boolean))A.push({t,G,o});
  }
  if(A.length<n)continue;
  for(let k=0;k<P.length;k++){
   if(K%P[k]===0)continue;
   const T=A.filter(row=>row.G<=best), suffix=Array(T.length+1);suffix[T.length]=Q[k].h;
   for(let j=T.length-1;j>=0;j--)suffix[j]=suffix[j+1]&T[j].o[k];
   const ids=[];
   function dive(start,holes,leave,priv){
    if(holes[k]&suffix[start])return;
    if(ids.length===n){
     const G=T[ids.at(-1)].G;if(G<best){best=G;sol=[];}
     sol.push([P[k],C,K,ids.map(j=>T[j].t)]);return;
    }
    const last=ids.length===n-1;
    for(let j=start;j<=T.length-(n-ids.length)&&T[j].G<=best;j++){
     const o=T[j].o, z=holes[k]&~o[k];
     if(!z||priv.some(v=>!(v&o[k])))continue;
     const next=holes.map((v,l)=>v&o[l]);
     if(last?Boolean(next[k]):next.some(v=>!v))continue;
     const other=leave.map(row=>row.map((v,l)=>v&o[l]));
     if(other.some(row=>row.some(v=>!v)))continue;
     ids.push(j);dive(j+1,next,[...other,holes],priv.map(v=>v&o[k]).concat(z));ids.pop();
    }
   }
   dive(0,Q.map(z=>z.h),[],[]);
  }
 }
 return [best,sol];
}
const tests=[[4,"any",7490,[[19,10,40,[47,52,115,187]]]],[4,"alt",9650,[[29,10,40,[19,124,187,241]]]],[5,"any",13650,[[29,10,40,[26,208,257,292,341]]]],[5,"alt",18890,[[29,10,40,[19,52,250,418,472]],[29,10,40,[52,199,250,418,472]]]],[5,"full",57330,[[29,980,350,[23,116,122,149,161]]]],[6,"any",13010,[[37,10,40,[19,52,82,187,292,325]]]],[6,"alt",13010,[[37,10,40,[19,52,82,187,292,325]]]],[6,"full",77910,[[31,230,80,[26,488,509,740,845,971]]]],[7,"any",30170,[[29,10,40,[52,325,341,481,544,682,754]],[29,10,40,[52,325,341,523,544,682,754]]]],[7,"full",138600,[[37,770,770,[32,95,101,113,152,173,179]]]]];
for(const [n,mode,h,w] of tests){
 const [best,rows]=global(n,h,mode);
 const sort=a=>a.map(r=>JSON.stringify(r)).sort().join(';');
 if(best!==h||sort(rows)!==sort(w))throw Error(JSON.stringify({n,mode,best,rows}));
 console.log(n,mode,best,rows);
}
```
