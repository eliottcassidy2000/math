# Rule30: exact minimum-gap doubling language through four inverse layers

2026-12-22. Extends the [raw-zero period ladder](https://github.com/eliottcassidy2000/math/blob/18bccb497e21a8530880503c6f71c46a12fe6b4f/research/euclid-rule30-depth13-deficit-three-and-raw-zero-necklace-period-ladder.md) and [packed period-192 threshold](https://github.com/eliottcassidy2000/math/blob/44f73e78dad40ce1939014953ce88e13924c29e9/research/gauss-rule30-raw-zero-first-period192-packed-necklace-frontier.md). For circular F(z)_t=z_t XOR (z_(t-1) OR z_(t-2)), the temporal inverse step is G_y(s)=2(y XOR [s!=0])+floor(s/2). The following concerns arbitrary nonconstant periodic words, then restricts to the nilpotent basin.

## 1. Consecutive doubling is impossible and the two halves are far apart

A nonconstant parent doubles iff its rank-two pair return swaps. The unordered surviving pair states are A={0,1}, B={0,2} or {0,3}, C={1,2} or {1,3}. After a 0 bit it is B. A 1 bit advances B->C->A->B, whereas 0 sends C to a singleton. Thus ones runs must have lengths 0 or 2 modulo 3, and an odd number of the latter produces a swap (the signed pair-return law).

If a double occurs, some run has length 2 modulo 3. In the doubled child, one of the two phases after its preceding zero is state 0. The next two parent ones send state 0 to 2 to 1, so the child contains 010: a single isolated one. Its own next inverse return therefore collapses. In particular there is exactly one same-period next lift, never immediately another doubling.

More quantitatively, let n be parent period, w its ones weight, r the number of ones runs of length 2 mod 3. The two n-halves of the doubled child have Hamming distance H=n-(w+r)/3. Indeed the pair A has high outputs both 0, while B and C have opposite high outputs; each 3-run of ones visits A once, and a final 2-run visits A once more. All zeros visit B. There is never a pair with both high bits 1. Thus total child weight is also H. Since r <= n-w (at least one zero per run), H>=2n/3. Since r is odd positive, H<=n-1. This is a literal separation bound across the two time sheets, not an estimate of the first-kill depth.

## 2. Exact four-phase graph for two doublings separated by one or two ordinary lifts

Let K=3 or 4, and update the physical K-layer quaternary stack with raw bit y, each G_y output feeding the next layer. A quadruple (a,b,c,d) of layer states records the four successive parent-period phases of a putative double/same.../double chain.

Write m=4^(K-1), N=4m. The full states are 0..N-1, with the lower layers the low base-4 digits. We require a mod m=c mod m, b mod m=d mod m, a mod4 != b mod4, a!=c, b!=d. These are exactly the lower period-two and top period-four conditions. Apply the same bit to all four states, retaining the quadruple only if these conditions still hold. A word w gives a chain with first and last layer doubling and all intervening layers same-period iff some quadruple goes to its cyclic rotation (b,c,d,a) under w. This is an exact finite graph: the four states are the phase starts of a physical periodic stack. Intermediate conditions persist because if two lower states merge they can never separate again under the same input. Conversely a path to the rotated tuple gives a valid periodic stack on repeating w four times. For a primitive nonconstant parent these are exact periods n->2n->...->4n.

Cyclic rotation R commutes with all edges; if a path x->Rx exists, iteration gives a closed path, so x and Rx must be in the same SCC. Conversely all paths within a rotation-stable SCC may be checked by its quotient under R, with an edge carrying its actual phase displacement in Z/4.

### K=3
Exact enumeration: 27,648 vertices, 32,000 arcs, 27,540 SCCs. Precisely two SCCs are rotation-stable. Each is a directed cycle on 16 vertices with label 1100 repeated four times. Rotation advances 4 or 12 steps on the two cycles. Hence the parent is a cyclic shift of an **odd repeat of 0011**, and every such word works in one of the two phase orientations. For primitive parents only period 4 works.

### K=4
Exact enumeration: 442,368 vertices, 512,000 arcs, 442,161 SCCs. Exactly one SCC is rotation-stable, with 88 vertices and 96 directed arcs. The quotient has 22 vertices and 24 arcs. There are only two branch nodes, alternately reached by paths:
```
12 -> 16   000         phase 0
12 -> 16   1100000000  phase +1
16 -> 12   000         phase 0
16 -> 12   1100000000  phase -1
```
This table gives the full exact language. A cyclic word is a concatenation of L long and S short packets in alternating branch directions. Returning to its starting quotient point requires L+S even, and rotating the phase by 1 requires L odd. Hence S odd as well. Conversely for any arrangement with L,S odd the accumulated phase is odd, and choosing the other initial branch reverses that phase, so one choice reads exactly +1. All closed paths traverse a branch point, so rotating the word loses no possible cases.

Equivalently, the admissible parent words are precisely those whose cyclic ones runs are all length 2, whose zero runs all have length 8+3s_i with s_i>=0, whose number L of ones runs is odd, and whose sum S of the s_i is odd. The period length n=10L+3S must be odd and at least 13. The smallest parent is 11 followed by eleven zeros; direct inverse gives lengths 13,26,26,26,52.

The number of labelled parent words of length n is therefore
```
sum_{L,S odd >=1, 10L+3S=n} n/L * binom(S+L-1,L-1).
```
Choose one marked start of a run, count ordered weak compositions of S among L gaps, divide by its L choices of mark. Primitive counting uses odd-divisor Möbius inversion, as even repeats cannot have odd L,S. Direct independent testing of every binary word of lengths 2..20 (not just SCC labels) gives 13 qualifying words at n=13, 19 at n=19, and zero at every other length in that range.

## Consequence for actual raw-zero basin

The primitive parent periods in the basin are 1 or 3*2^a. The first nonconstant period is 3. Between two successive doublings:
- zero intervening same-period layers impossible (isolated-one argument);
- one intervening layer impossible (requires primitive period 4);
- two intervening layers impossible (parent must be odd period >=13; the only odd nonconstant basin period is 3).

Thus every two successive doubling layers in the basin are separated by **at least four layers** (three intermediate lifts). In particular if t_a is first occurrence of period 3*2^a, t_1=4 gives t_a>=4a for a>=1. This bound is not near the observed late thresholds; its main content is an all-depth obstruction independent of actual nilpotent-basin census. No impulse center-column prize claim.

## Archive bridges
- [July rigid ternary tournament towers, run-transfer converse](https://github.com/eliottcassidy2000/math/commit/46125eaaade368718ae0e66c90aa1f128a0b01e0): a run grammar can prove a converse only when all reachable carriers are classified; here the finite phase SCC census supplies exactly that classification.
- [October Lucas mirrors and marked gap topology](https://github.com/eliottcassidy2000/math/commit/10bfc908db93dafe40cefbd3a64fbecb44a93ec5): the marked gap changes the space of feasible phase paths; here the literal zero-run increments 3 and phase signs distinguish two superficially similar corridors.
- [March root-based traversal signs](https://github.com/eliottcassidy2000/math/commit/2765d0e6ffbcb6e9ed3e1dea17ef4bf6615c8f84): signs depend on the traversed root, not a globally chosen unmarked endpoint; here the two equal-length long corridors have opposite phase shifts.

## Complete exact finite graph replay
```js
function census(K){
 const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),m=4**(K-1),N=4*m;
 const step=(y,s)=>{let t=0;for(let k=0;k<K;k++){let z=G(y,s>>>(2*k)&3);t|=z<<(2*k);y=z>>1}return t};
 const enc=(a,b,c,d)=>((a*N+b)*N+c)*N+d;
 const dec=x=>{let d=x%N;x=Math.floor(x/N);let c=x%N;x=Math.floor(x/N);let b=x%N;return[Math.floor(x/N),b,c,d]};
 let keys=[],id=new Map;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)if((a&3)!==(b&3))for(let c=a%m;c<N;c+=m)if(c!==a)for(let d=b%m;d<N;d+=m)if(d!==b){let x=enc(a,b,c,d);id.set(x,keys.length);keys.push(x)}
 let V=keys.length,e0=new Int32Array(V).fill(-1),e1=new Int32Array(V).fill(-1),E=[e0,e1],deg=new Int32Array(V),arcs=0;
 for(let i=0;i<V;i++){let v=dec(keys[i]);for(let y=0;y<2;y++){let j=id.get(enc(...v.map(s=>step(y,s))))??-1;E[y][i]=j;if(j>=0){deg[j]++;arcs++}}}
 let off=new Int32Array(V+1);for(let i=0;i<V;i++)off[i+1]=off[i]+deg[i];let back=new Int32Array(arcs),ptr=off.slice();for(let i=0;i<V;i++)for(let y=0;y<2;y++){let j=E[y][i];if(j>=0)back[ptr[j]++]=i}
 let seen=new Uint8Array(V),order=new Int32Array(V),count=0,stack=new Int32Array(V),next=new Uint8Array(V);
 for(let i=0;i<V;i++)if(!seen[i]){let sp=1;stack[0]=i;next[0]=0;seen[i]=1;while(sp){let v=stack[sp-1],s=next[sp-1];if(s<2){next[sp-1]++;let u=E[s][v];if(u>=0&&!seen[u]){seen[u]=1;stack[sp]=u;next[sp++]=0}}else{order[count++]=v;sp--}}}
 let comp=new Int32Array(V).fill(-1),sizes=[],first=[];
 for(let j=V-1;j>=0;j--){let i=order[j];if(comp[i]>=0)continue;let k=sizes.length,sp=1,c=0;stack[0]=i;comp[i]=k;while(sp){let v=stack[--sp];c++;for(let z=off[v];z<off[v+1];z++){let u=back[z];if(comp[u]<0){comp[u]=k;stack[sp++]=u}}}sizes.push(c);first.push(i)}
 let good=[];for(let j=0;j<sizes.length;j++){let i=first[j],[a,b,c,d]=dec(keys[i]);if(comp[id.get(enc(b,c,d,a))]===j)good.push(j)}
 let info=good.map(k=>({size:sizes[k],vertices:0,arcs:0,word:null,rotDist:null}));for(let z=0;z<good.length;z++){let k=good[z],p=info[z],i=first[k],v=i,w="",rot=null,seen2=new Set;for(let j=0;j<V;j++)if(comp[j]===k){p.vertices++;for(let y=0;y<2;y++)if(E[y][j]>=0&&comp[E[y][j]]===k)p.arcs++}
 if(p.arcs===p.vertices){let [a,b,c,d]=dec(keys[i]),r=id.get(enc(b,c,d,a));while(!seen2.has(v)){if(v===r)rot=w.length;seen2.add(v);let y=E[0][v]>=0&&comp[E[0][v]]===k?0:1;w+=y;v=E[y][v]}p.word=w;p.rotDist=rot}}
 
 let quotient=[];
 for(let k of good){
 function rotate(x){let [a,b,c,d]=dec(x);return enc(b,c,d,a)}
 function canon(x){let r=x;for(let h=1;h<4;h++){x=rotate(x);r=Math.min(r,x)}return r}
 let reps=[];for(let i=0;i<V;i++)if(comp[i]===k&&keys[i]===canon(keys[i]))reps.push(keys[i]);
 let rid=new Map(reps.map((x,i)=>[x,i]));
 let Q=reps.map(x=>{let i=id.get(x);return [0,1].map(y=>{let j=E[y][i];if(j<0||comp[j]!==k)return null;let w=keys[j],r=canon(w),h=0,t=r;while(t!==w){t=rotate(t);h++}return {y,v:rid.get(r),h}}).filter(Boolean)});
 quotient.push(Q);
 }
 return{K,V,arcs,scc:sizes.length,good:info,quotient};

}

for(let K of [3,4]){
 let r=census(K);
 if(K===3){if(r.V!==27648||r.arcs!==32000||r.scc!==27540||r.good.length!==2||r.good.some(g=>g.size!==16||g.arcs!==16||g.word!=="1100110011001100")||r.good.map(g=>g.rotDist).sort((a,b)=>a-b).join()!=="4,12")throw Error("depth3");}
 else{
 if(r.V!==442368||r.arcs!==512000||r.scc!==442161||r.good.length!==1||r.good[0].size!==88||r.good[0].arcs!==96)throw Error("depth4");
 let Q=r.quotient[0],B=Q.map((e,i)=>e.length>1?i:-1).filter(i=>i>=0),out=[];
 if(Q.length!==22||B.join()!=="12,16")throw Error("quotient");
 for(let i of B)for(let e of Q[i]){let w=""+e.y,h=e.h,v=e.v;while(!B.includes(v)){let z=Q[v][0];w+=z.y;h=(h+z.h)%4;v=z.v}out.push([i,v,w,h]);}
 if(JSON.stringify(out)!==JSON.stringify([[12,16,"000",0],[12,16,"1100000000",1],[16,12,"000",0],[16,12,"1100000000",3]]))throw Error("corridor");
 }
 console.log(JSON.stringify(r));
}

```
