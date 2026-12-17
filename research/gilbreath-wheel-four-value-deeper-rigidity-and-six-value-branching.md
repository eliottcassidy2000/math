# The prime-3 wheel still locks four-value tapes through depth six, but six values already branch

The [six-value depth-two theorem](https://github.com/eliottcassidy2000/math/blob/7ac515ca876e163ef7af3f67ab46921f22f302f3/research/gilbreath-depth-two-six-value-prime-wheel-forces-four-period-blocks.md) replaces sign periodicity with a mod-3 wheel. Here is a deeper finite result and the first clear model obstruction. At depths **3, 4, 5, 6**, when both bands have width one, the prime-3 wheel and a constant hot output residue mod 3 force **one** periodic stretch, with periods respectively **4, 8, 8, 8**. With width two, a recurrent branch already occurs at depth three, even after adding the prime-5 wheel.

## Exact finite model

Allowed half-gaps are B+e and B+H+e, 0≤e≤U integral. Require H>(L_d+C_d)U using the [shared-middle bound](https://github.com/eliottcassidy2000/math/blob/9cc40a8c1b49cb83bb8511467be757013a3a7043/research/gilbreath-noisy-band-shared-middle-two-fold-sharp-depth-four.md); in particular hot means output >C_dU. Throughout this range the true absolute folds have form H times the Boolean Pascal stencil plus an integer independent of H and B. Induct: equal-bit parents subtract a common H so the next value is independent of it; unequal-bit parents are ordered and the next value is H plus the difference of their error terms. The baseline B cancels in the first fold. Hence for hot outputs all phase choices in the wheel are faithfully represented by B,H modulo the wheel modulus and the desired output residue modulo 3. For each edge, retain the d current letters and first prime residue; append one letter, check the full hot window, and check every one of its d+2 prime endpoints against the wheel.

At U=1, the full 27-phase mod-3 census gives:

| d | Cyclic components across all phases | Length of each | Most cyclic components on a path | Most acyclic vertices on a path |
|---:|---:|---:|---:|---:|
| 3 | 40 | 4 | 1 | 5 |
| 4 | 30 | 8 | 1 | 6 |
| 5 | 80 | 8 | 1 | 9 |
| 6 | 182 | 8 | 1 | 15 |

Every cyclic component in this table is a simple directed cycle, checked by its internal outdegrees. Thus an actual hot/output-residue run has one exact periodic piece, if it has any, and at most the listed number of edges outside the cyclic stretch. Taking block boundaries across the cycle and applying the [primorial stride obstruction](https://github.com/eliottcassidy2000/math/blob/699a2d728ccee3225e9712deeb5b78296c9ced9a/research/gilbreath-prime-boundary-stride-lock-monotone-drift.md) gives O_d(log X) for actual consecutive primes. For bounded B,H there is also the uniform bound in terms of log(2+B+H) by the fixed period step. These are exhaustive finite bands at the stated depths, not a statement at all depths.

Actual consecutive primes (839,853,857,859,863,877,881,883,887) give half-gaps (7,2,1,2,7,2,1,2) and third row (4,4,4,4,4). They use the bands [1,2] and [7,8], although not every allowed letter occurs. An Eratosthenes sieve verified the full interval.

## Width-two counterexample with primes 3 and 5 both checked

Take bands [3,5] and [19,21], letters 0,1,2,3,4,5 in that order. Start with letters (1,5,4) at prime residue 11 modulo 15. Each of the following append blocks returns to exactly that state:
```
(3,2,3,4,5,1,5,4,5,1,5,4)
(5,1,5,4,3,2,3,4,5,1,5,4).
```
On both closed walks every modeled prime is coprime to 15, all outputs are hot, and the third row is 1 mod 3 throughout. The first appended letters differ. Concatenate the two length-12 blocks in any order: there are 2^m distinct words after m block choices, and an aperiodic sequence of choices gives an aperiodic gap tape because both blocks have equal length and are different. Thus the simple-cycle mechanism fails already at depth three even with both primes. This is a **finite-wheel** example; larger primes may forbid these choices, and no actual occurrence of the branching pair is asserted.

For U=2 modulo 3 there are already depth-three branching components; modulus 15 does not remove them. Across its 675 phase graphs at d=3, the cyclic SCC sizes (not periods when branching occurs) are 4, 8, 12, 21 with counts 1800, 54, 32, 16. At d=4 under the same wheel the sizes are 8 and 20 with counts 1086 and 12, again with branching. The extra prime is not a universal repair at these widths.

## Replay and mechanism

The [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) distinguishes feasibility of each local mark from recurrence across a fixed track. Here the endpoint includes the prime residue when a gap letter is reused. The [three-prime hexagon profile count](https://github.com/eliottcassidy2000/math/blob/0eed161650a0b55ea50e6761c2bb77d974a72251/research/heraclitus_integer_hexagon_two_profile_three_prime_density.md) suggested testing whether a second representation survives in the *same* marked unit: the branching certificate returns both walks to one identical state, rather than simply observing two cycles somewhere in a graph. The [finite quadratic checkpoint scope limit](https://github.com/eliottcassidy2000/math/blob/d90c555b5fa6214aa01858f86e51a320c00ee990/research/gilbreath-fixed-stride-prime-wheel-degree-two-boundary.md) likewise separates a uniform arithmetic obstruction from a finite-wheel admissible path. Neither test reaches the prime-2 wall.

```js
function graph(d,U,M,b,h,y){
 const g=2*(U+1),N=g**d,mod=(x,m=M)=>(x%m+m)%m;
 const A=Array.from({length:g},(_,i)=>({v:i%(U+1)+(i>U?M*100+h:0),gap:mod(2*(b+i%(U+1)+(i>U?h:0)))}));const ok=r=>{for(const p of [3,5,7])if(M%p===0 && r%p===0)return false;return true};
 const E=new Map();function inc(i){let L=Array.from({length:d},(_,j)=>Math.floor(i/g**(d-1-j))%g);let X=L.map(k=>A[k].v);
 for(let k=0;k<g;k++){
   let x=[...X,A[k].v];for(let a=0;a<d;a++)x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));
   if(x[0]<M*50||x[0]%3!==y)continue;
   const end=(i*g+k)%N;
   for(let r=0;r<M;r++)if(ok(r)){
    let cur=r,valid=true;for(const a of [...L,k]){cur=mod(cur+A[a].gap);if(!ok(cur)){valid=false;break;}}
    if(!valid)continue;
    const s=i*M+r,t=end*M+mod(r+A[L[0]].gap);
    if(!E.has(s))E.set(s,[]);if(!E.has(t))E.set(t,[]);
    E.get(s).push(t);
   }
 }
 }
 for(let i=0;i<N;i++)inc(i);
 const I=new Map(),low=new Map(),st=[],on=new Set(),cc=[],C=new Map();let time=0;
 function visit(i){I.set(i,++time);low.set(i,time);st.push(i);on.add(i);
 for(const j of E.get(i)){if(!I.has(j)){visit(j);low.set(i,Math.min(low.get(i),low.get(j)));}else if(on.has(j))low.set(i,Math.min(low.get(i),I.get(j)));}
 if(low.get(i)===I.get(i)){const c=[];let j;do{j=st.pop();on.delete(j);C.set(j,cc.length);c.push(j);}while(j!==i);cc.push(c);}
 }for(const i of E.keys())if(!I.has(i))visit(i);
 const cyclic=cc.map(c=>+(c.length>1||E.get(c[0]).includes(c[0])));
 const periods=[];let branching=null;
 for(let j=0;j<cc.length;j++)if(cyclic[j]){const c=cc[j];periods.push(c.length);for(const i of c){const f=E.get(i).filter(k=>C.get(k)===j);if(f.length>1&&!branching)branching={i,f,sz:c.length};}}
 const out=cc.map(()=>new Set());
 for(const [i,es] of E)for(const j of es)if(C.get(i)!==C.get(j))out[C.get(i)].add(C.get(j));
 const paths=[];function dp(i){if(paths[i])return paths[i];const T=[...out[i]].map(dp);return paths[i]=[cyclic[i]+Math.max(0,...T.map(t=>t[0])),1-cyclic[i]+Math.max(0,...T.map(t=>t[1]))];}
 cc.forEach((_,i)=>dp(i));
 return {periods,branching,mC:Math.max(0,...paths.map(z=>z[0])),mO:Math.max(0,...paths.map(z=>z[1])),n:E.size};
}
for (const [d,want,cap] of [[3,40,5],[4,30,6],[5,80,9],[6,182,15]]) {
  let count=0, maxOther=0;
  for(let b=0;b<3;b++)for(let h=0;h<3;h++)for(let y=0;y<3;y++){
    const r=graph(d,1,3,b,h,y);count+=r.periods.length;maxOther=Math.max(maxOther,r.mO);
    if(r.branching || r.mC>1 || r.periods.some(x=>x!==(d===3?4:8)))throw Error('cycles');
  }
  if(count!==want || maxOther!==cap)throw Error('census');
}
if(!graph(3,2,15,3,1,1).branching)throw Error('branch disappears');
```
