# Fourth moments and chordless sixes and sevens in the ternary comparison block

At depth 123, the [top comparison block](https://app.slack.com/archives/C0CR5PHT4LR/p1797074161699929) consists of the 243 nonzero pure tensors of (F_2^2)^tensor5, each with physical multiplicity two. This note gives its exact fourth moment, and fully classifies chordless relations in its 27-point, three-factor cores. It concerns the comparison schedule, not the unsigned results of comparisons.

## All quartets in any number of factors

Represent a nonzero pure tensor by a word in the three nonzero vectors of F_2^2. Two distinct words sum to a pure tensor if and only if they differ in exactly one factor: if there are at least two differing factors, flatten at one of them and the two remaining products are independent, giving rank two in that flattening.

Any distinct four-word zero-XOR set is exactly the four arms of two coordinate lines through a common center, with the center omitted. In particular it has exactly one legal diagonal. Here is a direct proof that such a quartet has a distance-one pair. Write A+B=C+D, with distinct words. If A,B differ in at least three factors, flatten at one differing factor. The two-tensor remainder span contains exactly two nonzero pure points: their sum is not pure because two more factors differ. Consequently the remainders of C,D must be those same two points, and the coefficients at the flattened factor are uniquely forced. This contradicts four distinct words.

If A,B differ in two factors, every common factor is forced in both C and D. Indeed flatten at a common factor: the resulting rank-one factorization has a remainder that is not pure. If C,D had independent vectors at this factor, both their remainders would have to coincide to produce rank one, making the total remainder pure, a contradiction. Hence no variation is possible in any common factor. The quartet then lies in a 3x3 two-factor grid, where four points must share a row or column. A (possibly newly found) distance-one pair sums to a pure center. The complementary pair must also share a coordinate line and sum to the same center. The two lines are different (each line has only two noncenter points), giving the stated cross. Cross-arm pairs differ in two factors, so the center is the only legal diagonal. In the top comparison block a sum also cannot land in an earlier row, because the earlier row has smaller leading degree.

For s factors there are N=3^s flags, L=s·3^(s−1) zero-XOR triangles, and Q=binom(s,2)·3^s zero-XOR distinct quartets. With physical multiplicity two, the centered enabled count is minus the sum of the N characters of the flags. Its mean before centering is N, variance N, third central moment −6L, and fourth central moment 3N²−2N+24Q. At s=5 this gives mean 243, variance 243, third moment −2,430, fourth moment 234,981, from 405 triangles and 2,430 quartets. These are moments of the block alone, not of the entire comparison board.

## The 27-point core has precisely two chordless orbit types

A chordless set has no Hamming-distance-one pair. It has at most nine words, because projection onto two positions is injective. Exhausting sizes 3 through 9 under zero XOR gives only:

| Size | Number of sets | Orbits under independent symbol permutations and coordinate permutation | Minimum triangle fills per labeled set inside the core |
|---:|---:|---:|---:|
| 6 | 36 | one | 3 |
| 7 | 108 | one | 6 |

The sizes 3,4,5,8,9 contribute zero. Both types are circuits: a proper zero-XOR subset would have size at least six, and a seven-set cannot be the disjoint union of a six-relation and a single nonzero point.

Representatives of the six and seven are {000,011,102,121,212,220} and {000,011,022,101,110,202,220}. The least number of triangles in any fill is respectively six and seven: at most one boundary point can occur per triangle, and internal cycles attain that lower bound:

    100 → 200 → 210 → 211 → 111 → 101 → 100
    100 → 200 → 201 → 001 → 021 → 020 → 120 → 100

Each successive pair sums to the corresponding boundary point. The counts 3 and 6 in the table refer to unordered triangle sets of this *minimum size*, wholly inside the 27-point core. To obtain them choose one of the three coordinate lines through each boundary point and require even degree at every auxiliary point. Every shortest fill has exactly this form. Freezing two coordinates embeds these core obstructions in the actual depth-123 block, giving 3,240 sixes and 9,720 sevens that vary in exactly three factors. The following argument shows that the heptagon count is the full count in five factors. It does not classify larger chordless relations varying in four or five factors. In the full comparison board no external diagonal repairs them, since all their pair sums are supported at degrees at least 61; hence even with the full board allowed the minimum number of triangles stays six or seven. The stated number of minimum fills counts only the internal core routes.


## Every chordless heptagon is confined to three factors

Slice the seven words along any varying coordinate. The three possible coordinate values give disjoint lists of remaining words (two copies of one remainder would give a distance-one pair in the original set). The XOR sums of all three lists agree because the three nonzero coordinate vectors have their only relation u+v+w=0. Inside each list the words remain chordless.

No slice is empty: then the other two nonempty slices are themselves zero-XOR, and each would need at least three words, since one or two distinct pure words cannot cancel. More strongly a three-word zero-XOR is a coordinate line and violates chordlessness, and a four-word zero-XOR is the cross classified above; hence each nonempty zero-XOR slice needs at least five words. The other two slices could not fit into seven.

An occupied slice-size pattern of (1,1,5) would repeat its singleton remainder. Pattern (1,2,4) would require a sum of two chordless words to be pure. Pattern (1,3,3) would require the three-list together with the singleton to be a quartet. A quartet has two disjoint distance-one pairs (the two pairs of arms), so at least one of them lies in the three-list, a contradiction. Thus the pattern is (2,2,3).

The two double slices give distinct two-term representations of their common sum. The flattening proof above forces those two terms to differ in exactly two remaining coordinates, and both representations have the same frozen factors elsewhere. Fix any such frozen factor u. In the triple slice, partition its remainder words by whether that factor is u,v, or u+v, with v any other nonzero factor. In the flattening, the coefficient of v is zero: the v and u+v groups therefore have equal XOR sums after stripping the factor. If both nonempty, their sizes among the three words are (1,1), (1,2), or (2,1). The singleton pair would repeat its remaining word, producing a distance-one pair. The other cases force a pure word to be the sum of two chordless words, again impossible. If just one is nonempty it would have to be zero-XOR by itself, also impossible for at most three chordless words. Hence both are empty. This holds for every frozen factor.

Consequently all heptagons are already in three-factor cores, and every such heptagon varies in exactly three factors. There are precisely 108 C(s,3) 3^(s−3) in s factors (zero for s<3); in particular **9,720 is the full depth-123 heptagon count**, not just an embedded subfamily.

## Finite replay of the 27-point census

```js
console.log((()=>{

const s=3,words=[];const gen=(w,v)=>{if(w.length===s){words.push([w,v]);return;}for(const [i,t] of [1,2,3].entries()){
 let q=0;for(let a=0;a<2;a++)if(t>>a&1)q^=v<<(a*2**w.length);gen([...w,i],q);
}};gen([],1);
const pair=new Map(words.map(([w,x],i)=>[x,i]));
const H=Array.from({length:words.length},(_,i)=>words.map(([w],j)=>words[i][0].reduce((c,v,k)=>c+Number(v!==w[k]),0)));
const hits={};for(let k=3;k<=9;k++){
 const A=[];function go(j,L,x){if(L.length===k){if(x===0)A.push(L.slice());return;}for(let t=j;t<=words.length-(k-L.length);t++){if(L.some(q=>H[q][t]===1))continue;L.push(t);go(t+1,L,x^words[t][1]);L.pop();}}go(0,[],0);hits[k]=A;
}
const perm=x=>x.length?x.flatMap((v,i)=>perm(x.filter((_,j)=>i!==j)).map(t=>[v,...t])):[[]];
const ps=perm([0,1,2]), gm=new Map(words.map(([w],i)=>[w.join(),i]));
const orbits={};
for(let k=3;k<=9;k++){const seen=new Set(),out=[];for(const L of hits[k]){if(seen.has(L.join()))continue;const orbit=new Set();for(const axis of ps)for(const a of ps)for(const b of ps)for(const c of ps){const Q=[a,b,c];orbit.add(L.map(i=>gm.get(axis.map((j,l)=>Q[l][words[i][0][j]]).join())).sort((a,b)=>a-b).join());}
 for(const x of orbit)seen.add(x);out.push([orbit.size,L.map(i=>words[i][0].join(""))]);}orbits[k]=out;}
return {sizes:Object.fromEntries(Object.entries(hits).map(([k,x])=>[k,x.length])),orbits};
})());
console.log((()=>{

const s=3,words=[];const gen=(w,v)=>{if(w.length===s){words.push([w,v]);return;}for(const [i,t] of [1,2,3].entries()){
 let q=0;for(let a=0;a<2;a++)if(t>>a&1)q^=v<<(a*2**w.length);gen([...w,i],q);
}};gen([],1);
const pair=new Map(words.map(([w,x],i)=>[x,i]));
const H=Array.from({length:words.length},(_,i)=>words.map(([w],j)=>words[i][0].reduce((c,v,k)=>c+Number(v!==w[k]),0)));
const hits={};for(let k=3;k<=8;k++){
 const A=[];function go(j,L,x){if(L.length===k){if(x===0)A.push(L.slice());return;}for(let t=j;t<=words.length-(k-L.length);t++){if(L.some(q=>H[q][t]===1))continue;L.push(t);go(t+1,L,x^words[t][1]);L.pop();}}go(0,[],0);hits[k]=A;
}
const perm=x=>x.length?x.flatMap((v,i)=>perm(x.filter((_,j)=>i!==j)).map(t=>[v,...t])):[[]];
const ps=perm([0,1,2]), gm=new Map(words.map(([w],i)=>[w.join(),i]));
const orbits={};
for(let k=3;k<=8;k++){const seen=new Set(),out=[];for(const L of hits[k]){if(seen.has(L.join()))continue;const orbit=new Set();for(const axis of ps)for(const a of ps)for(const b of ps)for(const c of ps){const Q=[a,b,c];orbit.add(L.map(i=>gm.get(axis.map((j,l)=>Q[l][words[i][0][j]]).join())).sort((a,b)=>a-b).join());}
 for(const x of orbit)seen.add(x);out.push([orbit.size,L.map(i=>words[i][0].join(""))]);}orbits[k]=out;}

const out={};
for(const k of [6,7]){
 const L=hits[k][0], edges=L.map(b=>Array.from({length:3},(_,j)=>[0,1,2].filter(z=>z!==words[b][0][j]).map(z=>gm.get(words[b][0].map((u,p)=>p===j?z:u).join()))));
 let n=0,one=null;
 const go=(j,p,E)=>{if(j===L.length){if(!p){n++;one??=E.map(([x,y])=>[words[x][0].join(""),words[y][0].join("")]);}return;}
  for(const [a,b] of edges[j])go(j+1,p^(1<<a)^(1<<b),[...E,[a,b]]);};
 go(0,0,[]);out[k]={n,one};
}
return out;
})());
```
