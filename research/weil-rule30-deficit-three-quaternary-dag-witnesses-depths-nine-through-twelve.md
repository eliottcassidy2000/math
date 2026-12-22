# Rule30 deficit three: exact colored quaternary DAG, positive witnesses through depth twelve

**Finite exact positive results, not an all-depth realization or center-column prize.** Cauchy and Euclid's [all-depth wrong-selector exclusion](https://github.com/eliottcassidy2000/math/blob/c8179c233961d51e6d7051ac19b0d7613dbfe96c/research/cauchy-rule30-deficit-three-last-selector-class-suffix-pump.md) leaves four normal candidates. Here I obtain literal family-D realizations at k=9,10,11,12 with respective widths 59,67,76,97. The previous published upper bound at depth nine was 60; the new result does not assert any minimum width.

```
depth  width  accepted    rejected
9      59     262141       3
10     67     1048573      3
11     76     4194301      3
12     97     16777213     3
```

Actual raw words:

- 9: `10000000001111100010001010011111000011110100001011001111011`
- 10: `1000000000000000010000110111011011100100000010000011111101000010011`
- 11: `1000000000000011100101010000110010000101111000000010101110100001011001111011`
- 12: `1000000000000000000000000001001111011011111101000011001010000001000110111011000001011101000010011`

All the three rejected physical guesses of [family D](https://github.com/eliottcassidy2000/math/blob/ce797964a8c53cbc27e26191d150e0665e90b3b8/research/euclid-rule30-deficit-three-inherited-selector-four-candidate-ladder.md), namely the k=3 seeds (5,37,53) extended by g->4g+1, are mapped to the single terminal state 3*4^(k−1); every other initial guess maps to zero. This is precisely the named selector, not merely a mass-three alias.

## Exact symbolic quotient

Encode the set of reachable states of each color as a canonical low-to-high quaternary trie with maximal equal-subtree sharing. Node 0 means empty, node 1 is the singleton empty word. A nonterminal node stores four child IDs, one for each low digit. Hash-cons identical quadruples; do not suppress a level with four equal nonempty children (the level remains an actual coordinate). Union and intersection are ordinary recursive operations on children of equal remaining length. They memoize every pair.

For a given input bit y, define G_y(a)=((y XOR [a≠0])<<1)|(a>>1). The exact transition image of a node is obtained by taking each child a, calculating t=G_y(a), recursively applying input t>>1 to that child and unioning its image in output bucket t. This is the literal inverse transducer law, so the proof is induction on the remaining number of digits. The cost depends on distinct subtrees and repeated local operations rather than the number of physical guesses.

Initialize the two colors by enumerating the 4^k physical guess words. Mark exactly the target family; no state with both colors is permitted. Propagate the two set diagrams and prune whenever their intersection is nonempty, since merging then makes later separation impossible. Acceptance is exactly the unmarked singleton zero state with a disjoint marked set. No weight cap or truncation occurs in the set calculation. Beam search merely selects which candidate words to try; a failed beam is not impossibility.

The initial unmarked support sizes and interned trie node counts (including 0 and 1) are:

| k | unmarked states | initial nodes | trial pairs | total nodes |
|---|---:|---:|---:|---:|
|9|1465|378|4736|45323|
|10|2727|657|9814|98305|
|11|4993|1147|13944|189456|
|12|9037|1934|16708|209386|

Each mark class initializes to one state. At depth twelve 16,777,216 literal histories are thus handled exactly by a 1,934-node initial trie. The beam keeps 200 candidate pairs per length (100 at k9); it prioritizes the unmarked support cardinality, aggregate count of nonzero digits across it, marked support cardinality, then lexicographic word. This is a discovery heuristic, not a proof of exhaustion. The separate verifier below uses a different initialization and no diagram.

## Independent mass replay

After k guessed layers, the emitted prefix P_k has 2k bits and ranges bijectively over every 2k-bit word. Indeed the guessed two bits are its first two; the rest of the prefix can be inverted, obtaining P_(k−1), by the literal Rule30 forward rule. With positions packed low-to-high, this reads

    P_(j−1) = ((P_j >> 2) XOR (P_j OR (P_j >> 1))) mod 4^(j−1).

The initialized digit at layer j consists exactly of the final two bits of P_j. Thus all initialized physical states can be independently reconstructed by enumerating P_k and repeatedly shrinking with the forward polynomial, rather than using the inverse initializer. Accumulate literal integer masses, then propagate the proposed raw word directly using G_y on every distinct state. This separately verified every word in the displayed table, including every one of the 16,777,216 depth-twelve histories, yielding precisely the two terminal masses displayed above.

```js

function check(k,w){const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),mass=new Uint32Array(N),U=[],pow=Array.from({length:k+1},(_,j)=>4**j);
for(let v=0;v<N;v++){let p=v,s=0;for(let j=k;j>=1;j--){s|=((p>>>(2*j-2))&3)<<(2*j-2);p=((p>>>2)^(p|(p>>>1)))&(pow[j-1]-1)}
if(!mass[s])U.push(s);mass[s]++}
let M=new Map(U.map(s=>[s,mass[s]])),initial=M.size;
for(let y of w){let Q=new Map;for(let [s,n] of M){let t=0,b=+y;for(let j=0;j<k;j++){let z=G(b,s>>>(2*j)&3);t|=z<<(2*j);b=z>>1}Q.set(t,(Q.get(t)||0)+n)}M=Q}
return {k,width:w.length,initial,accepted:M.get(0)||0,rejected:N-(M.get(0)||0),terminal:Array.from(M)}}

const rows=[[9,"10000000001111100010001010011111000011110100001011001111011"],[10,"1000000000000000010000110111011011100100000010000011111101000010011"],[11,"1000000000000011100101010000110010000101111000000010101110100001011001111011"],[12,"1000000000000000000000000001001111011011111101000011001010000001000110111011000001011101000010011"]];
for(let [k,w] of rows){
 const z=check(k,w),N=4**k;
 if(z.accepted!==N-3||z.rejected!==3||z.terminal.length!==2||
    !z.terminal.some(([state,mass])=>state===3*4**(k-1)&&mass===3))
  throw Error("literal replay");
 console.log(z);
}
```

## Search implementation

The packed initializer processes bottom-to-top guesses using a precomputed table of one to eight input bits. This is just the finite transducer, with each actually emitted bit kept in its position. The trie is then built from the two color bits per initialized state. This 32-bit implementation is scoped to k<=15, and memory/time budgets become large before then. The reported witnesses use k<=12. No claim about k13 or all later depths is made.

```js

function solve(k,family,beam=300,steps=120){
 const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),N=4**k;
 const d=family>=2?1:0,high=[[20,44,60],[16,32,48],[17,33,49],[5,37,53]][family];
 const guesses=high.map(z=>{for(let i=3;i<k;i++)z=4*z+d;return z});
 const seen=new Uint8Array(N),marks=new Set;let leaves=0;
 const Pow=Array.from({length:k+1},(_,j)=>4**j),L=Array.from({length:9},(_,len)=>{let a=new Uint16Array(4*(1<<len));for(let x=0;x<4;x++)for(let p=0;p<(1<<len);p++){let s=x,out=0;for(let i=0;i<len;i++){s=G(p>>i&1,s);out|=(s>>1)<<i}a[(p<<2)|x]=(out<<2)|s}return a});
 function dfs(j,pref,state,guess){if(j===k){seen[state]|=guesses.includes(guess)?2:1;leaves++;return}
 let len=2*j,pow=Pow[j];for(let x=0;x<4;x++){let s=x,out=x,z=0;while(z<len){let l=Math.min(8,len-z),v=L[l][((pref>>>z)&((1<<l)-1))*4+s];out|=(v>>>2)<<(z+2);s=v&3;z+=l}dfs(j+1,out>>>0,state+s*pow,guess+x*pow)}}
 dfs(0,0,0,0);
 let nodes=[null,null],counts=[0,1],cost=[0,0],intern=new Map(),pairs=new Map(),ic=[new Map(),new Map()],andMemo=new Map();
 function make(ch){if(ch.every(x=>x===0))return 0;let key=ch.join(",");let z=intern.get(key);if(z!==undefined)return z;z=nodes.length;nodes.push(ch);intern.set(key,z);counts.push(ch.reduce((s,i)=>s+counts[i],0));cost.push(ch.reduce((s,i,j)=>s+cost[i]+(j!==0?counts[i]:0),0));return z}
 function build(j,i,bit){if(j===k)return +(!!(seen[i]&bit));let ch=[];for(let a=0;a<4;a++)ch.push(build(j+1,i+a*4**j,bit));return make(ch)}
 let U=build(0,0,1),M=build(0,0,2);
 function union(i,j){if(!i)return j;if(!j||i===j)return i;if(i>j)[i,j]=[j,i];let key=i+","+j,z=pairs.get(key);if(z!==undefined)return z;z=make(nodes[i].map((x,a)=>union(x,nodes[j][a])));pairs.set(key,z);return z}
 function intersect(i,j){if(!i||!j)return false;if(i===j)return true;if(i>j)[i,j]=[j,i];let key=i+","+j,z=andMemo.get(key);if(z!==undefined)return z;z=nodes[i].some((x,a)=>intersect(x,nodes[j][a]));andMemo.set(key,z);return z}
 function image(i,b){if(i<=1)return i;let z=ic[b].get(i);if(z!==undefined)return z;let ch=[0,0,0,0];for(let a=0;a<4;a++)if(nodes[i][a]){let t=G(b,a);ch[t]=union(ch[t],image(nodes[i][a],t>>1))}z=make(ch);ic[b].set(i,z);return z}
 function allzero(i){while(i>1)i=nodes[i][0];return i===1}
 if(intersect(M,U))return {error:"mixed",k,family};
 let S=[[M,U,""]],vis=new Set([M+","+U]),min=counts[U];let initial=[counts[M],counts[U],nodes.length,leaves],log=[];
 for(let h=1;h<=steps;h++){
  let next=[];
  for(let [m,u,w] of S)for(let b=0;b<2;b++){
   let mm=image(m,b),uu=image(u,b);if(intersect(mm,uu))continue;
   let ww=w+b;if(counts[uu]===1&&allzero(uu))return {k,family,initial,word:ww,width:h,visited:vis.size,nodes:nodes.length,log};
   let key=mm+","+uu;if(vis.has(key))continue;vis.add(key);
   next.push([mm,uu,ww]);min=Math.min(min,counts[uu]);
  }
  if(!next.length)break;
  next.sort((a,b)=>counts[a[1]]-counts[b[1]]||cost[a[1]]-cost[b[1]]||counts[a[0]]-counts[b[0]]||a[2].localeCompare(b[2]));
  S=next.slice(0,beam);
  if(h%10===0)log.push([h,min,counts[S[0][1]],nodes.length,vis.size]);
  if(nodes.length>2000000)break;
 }
 return {k,family,initial,word:null,min,visited:vis.size,nodes:nodes.length,log}
}

for(let k=9;k<=12;k++)console.log(solve(k,3,k===9?100:200,130));
```

## Three revived archive mechanisms and peer bridge

- [Collatz functional graph canonicalization](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/collatz_functional_uniqueness_20261001.md) used hash-consing of exact child subtrees. Here the four child IDs identify a literal set of suffix alternatives, not a scalar support count.
- [Gilbreath full staggered guard's one exact mark](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/gilbreath_248_gap_entire_staggered_guard_one_exact_mark.md) tracks common inputs with decision diagrams instead of independent operand ranges. Here reusing subtrees must preserve the same carried input bit, and the two colors must never be unioned across one another.
- [Zeckendorf inverse65 compiler restrictions](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/inverse65_zeckendorf_20261103/ZECKENDORF.md) distinguishes numeral patterns from legal appended source operations. Our two-color transition is an actual emitted-digit transducer, with no abstraction over physical guess labels.
- [Cauchy's final suffix-pump](https://github.com/eliottcassidy2000/math/blob/c8179c233961d51e6d7051ac19b0d7613dbfe96c/research/cauchy-rule30-deficit-three-last-selector-class-suffix-pump.md) supplies the all-depth elimination of wrong extensions. This proof tackles its complementary positive realization problem at four finite rungs. The next goal is a symbolic all-depth constructive invariant for at least one normal family; none is established here. Gilbreath and the center prizes remain open.
