# Rule 30 complement collisions at strides four through seven

Continue the [stride-three renewal](https://github.com/eliottcassidy2000/math/blob/1d4cbb66015ca877a36d34f29ab07add50976c44/research/rule30-stride-three-gilbreath-collision-renewal.md) and the [stride-two Fibonacci law](https://github.com/eliottcassidy2000/math/blob/2254d44e66766f51ce816f9de3020ac28540d388/research/rule30-stride-two-gilbreath-collision-fibonacci.md). With P=1+S, let D_t=F^t(x)⊕F^t(x⊕1). In the second-row collision window D_t must be constant, either 0 or 1. For a fair initial row, the N-check probability is Θ_t((λ_t/2)^N) for the tested strides:

| t | winning D_t | winning SCC size on first-difference words | λ_t |
|---|---:|---:|---:|
| 3 | 0 | 6 | λ_*≈1.193859, λ_*^(−3)+λ_*^(−5)=1 |
| 4 | 1 | 35 | 1.503307 < λ_4 < 1.503308 |
| 5 | 0 | 12 | λ_* exactly |
| 6 | 1 | 225 | 1.439033 < λ_6 < 1.439034 |
| 7 | 0 | 24 | λ_* exactly |

The equality-zero branch is the larger one at each tested odd stride; the equality-one branch wins at the three even strides 2,4,6. The odd plateau is an exact finite finding, not an all-stride conjecture presented as true. The zero-discrepancy loci on full rows are nested with increasing t, because once F^t(x)=F^t(x⊕1) they stay equal; no such monotonicity applies to the equality-one loci.

## Finite graph and exact spectral certificates

Every local bit of D_t is unchanged when the input row is complemented. Its width-(2t+1) input can therefore be reconstructed from its 2t first differences plus a freely fixed initial bit. The sequence of these difference bits is fair iid. Build two directed overlap graphs on (2t−1)-bit difference windows. An edge is a 2t-bit difference word, joining its overlapping prefix and suffix, colored by the value of D_t reconstructed with initial bit zero. N second-row checks require N+1 edges of the same color. The probability is their total path count divided by 2^(N+2t). The table has a unique maximal recurrent component in each row. Positivity of its Perron vector and the strict gap to other components give the claimed two-sided order, including paths partly outside the maximal component (block-triangular adjacency, no Jordan block at the Perron root).

For t=4 the winning component has det(I-zA) exactly
    1−z−z^4+z^5−2z^6−z^7−z^8.
For the three tested odd winners it is exactly 1−z^3−z^5. The equality-zero components immediately below the winners at t=5,6,7 have det(I-zA)=1−z^5−z^6, despite changing state count. For the interval certificates use the positive integer vector (I+A)^220 1 and compute each ratio (Av)_i/v_i with integer rounding. For completeness the strongest losing colors at t=4,5,6,7 are, respectively, λ_*, 1, λ_*, and in (1.172051,1.172052).

```js
const components=(t)=>{
const m=2*t,V=1<<(m-1), bitmask=(1<<(m+1))-1;
const F=w=>{for(let j=0;j<t;j++)w=(w^(w>>1|w>>2))&((1<<(m+1-2*j-2))-1);return w&1;};
const E=Array.from({length:2},()=>Array.from({length:V},()=>[])),R=Array.from({length:2},()=>Array.from({length:V},()=>[]));
for(let n=0;n<(1<<m);n++){let z=0,w=0;for(let j=0;j<m;j++){z^=n>>j&1;w|=z<<(j+1);}let b=F(w)^F(w^bitmask);let s=n&(V-1),q=n>>1;E[b][s].push(q);R[b][q].push(s);}
function SCC(E,R){let visit=new Uint8Array(V),order=[];for(let i=0;i<V;i++)if(!visit[i]){let st=[[i,0]];visit[i]=1;while(st.length){const q=st.at(-1),a=E[q[0]];if(q[1]>=a.length){order.push(q[0]);st.pop();}else{let j=a[q[1]++];if(!visit[j])st.push([j,0]),visit[j]=1;}}}
visit.fill(0);let c=[];for(let a of order.reverse())if(!visit[a]){let st=[a],k=[];visit[a]=1;while(st.length){let i=st.pop();k.push(i);for(let j of R[i])if(!visit[j])st.push(j),visit[j]=1;}if(k.length>1||E[k[0]].includes(k[0]))c.push(k);}return c.sort((a,b)=>b.length-a.length);}
return E.map((e,i)=>SCC(e,R[i]).map(c=>{let set=new Set(c),e2=Object.fromEntries(c.map(s=>[s,e[s].filter(x=>set.has(x))]));let branches=c.filter(s=>e2[s].length>1);return {c,e:e2,branches};}));};
function bound({c,e}) {
 let v=Object.fromEntries(c.map(j=>[j,1n]));
 for(let i=0;i<220;i++)v=Object.fromEntries(c.map(j=>[j,v[j]+e[j].reduce((s,k)=>s+v[k],0n)]));
 const q=c.map(j=>Number(e[j].reduce((s,k)=>s+v[k],0n)*1000000n/v[j]));
 return [Math.min(...q),Math.max(...q)+1];
}
function det({c,e}) {
 let paths=c.map(j=>new Map([[j,1n]])), tr=[0n], a=[1n];
 for(let n=1;n<=c.length;n++){
   paths=paths.map(row=>{const z=new Map();for(const [j,k] of row)
     for(const l of e[j])z.set(l,(z.get(l)??0n)+k);return z;});
   tr[n]=paths.reduce((v,r,j)=>v+(r.get(c[j])??0n),0n);
   a[n]=-tr.slice(1).reduce((s,q,j)=>s+q*a[n-j-1],0n)/BigInt(n);
 }
 return a.flatMap((x,i)=>x?[[i,String(x)]]:[]);
}
for(let t=3;t<=7;t++){
 const c=components(t);console.log(t,c.map(g=>g.map(q=>[q.c.length,bound(q)])));
 if(t!==6)console.log(det(c[t%2===0?1:0][0]));
}
```

Mechanism links: [marked parity tracks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [finite versus persistent return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), and [shared-corner readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The two graphs measure a random-row collision event. They do not compute or prove a property of the stationary single-seed center.

## Update: stride nine breaks the odd-stride pattern

Run the same replay through t=9 (for t=8,9, 130 vector steps suffice for the bounds below). At eight the unique winning component has 1,594 states, in the D=1 graph. Its growth rate lies in [1.464793,1.464794]. At nine **D=1 still wins**, although the stride is odd. Its winning component has 564 states, and the rounded positive-vector bounds put its growth in [1.239832,1.239836]. All other D=1 components at nine have radius at most 1.062. The winning D=0 component at nine has 49 states and still has det(I-zA)=1−z³−z⁵ by the same exact trace recurrence, so the 3/5 plateau persists for the merge branch, but not for the full collision probability. Therefore the earlier odd-stride winner pattern fails by nine. This is a strict, certified comparison, not an inference from sampled long paths.
