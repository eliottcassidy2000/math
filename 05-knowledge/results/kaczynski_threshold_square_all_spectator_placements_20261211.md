# All spectator placements for the four-flop square reduce to two gap tallies

2026-12-11. Combine [Hadamard's gap transport](hadamard_flop_spectator_gap_transport_20261211.md) and Euler's descending comparison network. For the four-flop square, add arbitrarily many independent spectator letters. Take any two endpoint words, with any placements and orders of the spectators. Write K for their ordinary Kendall inversion distance, and N_(ij) for the number of spectators that start in core gap i and finish in core gap j (gaps numbered 0 through 4).

For 248 of the 256 ordered pairs of legal core words, the full legal distance is exactly K, independently of the spectator data. For the other eight ordered pairs it is exactly

    K + 2 + 2 min(N_(1,3), N_(3,1)).

The exceptional pairs are precisely ABDC → DCAB and its relabelings preserving the two forbidden diagonals AD and BC. This fully generalizes [the two spectator chains](kaczynski_threshold_interleaving_spectator_cost_20261211.md) for this one square: one may add arbitrary extra spectators and reorder all spectators between endpoints. The square has no additional tax except from the two displayed off-diagonal gaps. This is a statement about independent letters in the threshold arrangement.

## Comparison network and endpoint rank

Label core letters 0,1,2,3 in their initial order. The actual endpoint permutation is pi. For any core route apply the adjacent positions in the route also to a separate permutation w, starting at 0123 but swapping in w only when the pair is increasing. Let R_w(i,j) count letters below i in the first j entries of w. The gap cost is i+j-2R_w(i,j); all actual core swaps use interior gaps, so no boundary charge is involved. By contrast the number of endpoint inversions between a spectator in those gaps and the core is i+j-2R_pi(i,j), the size of the symmetric difference of its preceding core sets. Hadamard's gap-transport result allows adding these individual gap costs plus the spectator-only inversion number.

For the representative exceptional pair, pi=2301. In the augmented graph (core word,w), the only final permutations and their shortest route lengths are

    w        length   R_pi - R_w
    2310       6      1 at (1,3)
    3201       6      1 at (3,1)
    3210       8      1 at both (1,3) and (3,1).

The last option is dominated irrespective of spectator placements. The ordinary core distance is four in this case, yielding the formula. For the other core pairs, a reduced legal core word already reaches w=pi: along a minimum-inversion route each reversal adds one inversion, so the conditional and actual permutations coincide. The gap formula then attains the ordinary mixed lower bound for every spectator simultaneously.

## Complete finite replay

```js
const all=[];
function perms(s,r){
 if(!r){all.push(s);return;}
 for(let i=0;i<r.length;i++)perms(s+r[i],r.slice(0,i)+r.slice(i+1));
}
perms("","ABCD");
const V=all.filter(x=>!(/^(AD|DA|BC|CB)/.test(x))), allowed=new Set(V);
const swap=(s,j)=>s.slice(0,j)+s[j+1]+s[j]+s.slice(j+2);
const inv=s=>[...s].reduce((a,x,i)=>a+[...s.slice(i+1)].filter(y=>x>y).length,0);
function rank(w,i,j){return [...w.slice(0,j)].filter(x=>+x<i).length;}
let detours=0;
for(const src of V){
 const Q=[[src,"0123"]],d=new Map([[src+"0123",0]]);
 for(let z=0;z<Q.length;z++){
   const [x,w]=Q[z];
   for(let j=0;j<3;j++){
     const a=swap(x,j),b=w[j]<w[j+1]?swap(w,j):w,k=a+b;
     if(allowed.has(a)&&!d.has(k)){d.set(k,d.get(x+w)+1);Q.push([a,b]);}
   }
 }
 for(const y of V){
   const pi=[...y].map(x=>src.indexOf(x)).join("");
   if(d.get(y+pi)===inv(pi))continue;
   detours++;
   if(pi!=="2301")throw Error("unexpected obstruction");
   const list=Q.filter(([x])=>x===y).map(([x,w])=>w+":"+d.get(x+w)).sort().join(",");
   if(list!=="2310:6,3201:6,3210:8")throw Error("terminal fan");
   for(const w of ["2310","3201","3210"])for(let i=0;i<=4;i++)for(let j=0;j<=4;j++){
      const want=+(i===1&&j===3&&w!=="3201"||i===3&&j===1&&w!=="2310");
      if(rank(pi,i,j)-rank(w,i,j)!==want)throw Error("rank defect");
   }
 }
}
if(detours!==8)throw Error("exception count");
```
