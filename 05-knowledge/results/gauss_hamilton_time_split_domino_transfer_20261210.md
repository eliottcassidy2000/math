# Time-split domino interlacement and the two-layer Hamilton language

**Proved, for the balanced-layer model of three-step cyclic Cayley digraphs.** This extends [Kaczynski's labeled minimum-budget count](https://github.com/eliottcassidy2000/math/commit/71c985d8f4d8c9fb22615896cd79701a0171dc22) and [Euler's one-layer interlacement](https://app.slack.com/archives/C0CR5PHT4LR/p1796939571420399). [Weil also obtained the two-domino cross-layer count](https://github.com/eliottcassidy2000/math/commit/fa583c91db9346e9850daa5c2079dbee61a77f2c); the new all-budget classification below is for two labeled layers and unit wrap ±1.

## Arbitrary budgets and touching or repeated swaps

Absorb any fixed rotations into the wrap, rotating the coordinate in each layer as needed. Let R be the remaining site rotation and let P=R t1 … tm be the chronological list in **written product order**, rightmost factor applied first. Every t is an adjacent site swap; each layer is a matching. Suppose R has c cycles. A candidate with m<c−1 fails automatically. For a residual rotation of step u on q sites use c=gcd(q,u), and take bridge swaps s_i=(i−1,i) for i=1,…,c−1; they merge adjacent residue classes successively. Then C=R s1 … s_(c−1) is one cycle and

    P = C s_(c−1) … s1 t1 … tm.

On C, replace each site by consecutive **distinct** ports for the endpoints of all swaps touching that site, using reverse written order within every site. Give every swap its own chord between its two ports, even if it repeats a previous swap. Fix a dummy port at a site with no swaps. Let A over F₂ be the chord-interlacement matrix: A_ef=1 exactly when the distinct endpoints alternate in the circular order. Then

    number of cycles of P = 1 + nullity_F₂(A).

Indeed, following the successor around a site encounters swap ports in the same order in which P applies their transpositions. Switching each port to its partner's successor reproduces the swaps before traversing C to the next site. The evaluation order increases after every swap inside a site, so no circuit can be trapped in the intra-site traversal; contracting the ports recovers the permutation cycles. To see the nullity formula directly for this enlarged single circle, color each switched circuit by a bit. At both endpoints of chord e the jump in gap color along the original circle is the same, say y_e (the two switch constraints identify opposite gaps). Given one base gap color, all gap colors are recovered from the endpoint jumps. For a chord, its outgoing gap at one end must equal its incoming gap at the other; their difference is the sum of jumps strictly between the two ends. Chords with both endpoints inside cancel, yielding precisely (Ay)_e. The other switch constraint is equivalent. Thus the dimension of the coloring space is 1+nullity(A). This is the Cohn–Lempel computation on a time-split carrier, with a deterministic bridge for nonunit wrap.

This gives an exact test using m+c−1 rows, independent of board order except for reading the cyclic port order. It handles fixed rotations, simultaneous disjoint swaps, touching across layers, and repeats. In particular, two occurrences of the same swap need two ports at each end, not a collapsed endpoint test.

## Two flexible layers, wrap +1: an exact four-state transfer

Let q≥3 and write P=R A B, with R(i)=i+1 and matchings A,B; subscripts of physical edges (i,i+1) are cyclic. Label each **edge start** by 0, A, B, or X (present in both). Then P is Hamilton exactly for cyclic words satisfying:

* Every A is followed by B, and every B is preceded by A.
* Every X has zero on both sides.

In detail, disjoint physical edges in the unit cyclic order cannot interlace. Repeat occurrences interlace, by the same ordering of their ports at both endpoints, and cannot meet any other selected domino since both layer slots are occupied. Two distinct touching starts i,i+1 interlace exactly when their labels are A then B: at the common site the B port precedes the A port. Each single-layer entry can therefore have at most one interlacement neighbor. Over F₂ the interlacement matrix is a direct sum of isolated zero slots and two-by-two exchange blocks, giving exactly the stated test. Conversely, the permitted words automatically give legal matchings, since no neighboring starts have any layer in common. The wrap −1 case reverses the cyclic convention.

If a,b mark counts in the two respective layers, in state order 0,A,B,X the full repair polynomial is

    trace( M(a,b)^q ),       M(a,b) =
      [ 1  a  0  ab ]
      [ 0  0  b   0 ]
      [ 1  a  0   0 ]
      [ 1  0  0   0 ].

A repeated swap and a touching pair each consume one domino from **each** layer. A repeated swap needs guards; touching repair pairs can abut, unlike the two-zero guards in [Euler's inverse-length-2, one-layer code](https://app.slack.com/archives/C0CR5PHT4LR/p1796939582701229). At q=4 the polynomial is 1+8ab+4a²b²: two full alternating AB patterns and two opposite X patterns contribute its top coefficient. The construction separates physical occupancy from the ordering that carries the Hamilton information.

For completeness, for arbitrary unit wrap u and B distinguishable flexible layers the total two-domino coefficient with equal weight is q[B(ℓ−1)+2ℓ binom(B,2)], ℓ=min(u⁻¹ mod q,q−(u⁻¹ mod q)). A same-layer pair contributes only disjoint crossings, q(ℓ−1). For each distinct pair of layers the disjoint crossings occur in both assignments. Identical swaps contribute q, since they cancel. Of the two assignments for each touching pair exactly one works: splitting the base cycle at the first chord puts the third site on opposite sides depending on which swap was first, and the second swap must merge rather than split. This recovers Weil's coefficient.

## Exact replay

The following checks 248 unit-wrap/two-domino parameter sets, 7,120 pairs of two-layer matchings at ±1, and 840 deterministic samples of arbitrary ordered adjacent swaps, including nonunit wraps and repeats. Run with Node.js.

```js
function check(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cycles=p=>{let s=new Set,c=0;for(let i=0;i<p.length;i++)if(!s.has(i)){c++;for(let j=i;!s.has(j);j=p[j])s.add(j)}return c};
const rot=(q,u)=>Array.from({length:q},(_,i)=>(i+u)%q);
const append=(p,[a,b])=>{[p[a],p[b]]=[p[b],p[a]]};
const edges=q=>rot(q,0).map(i=>[i,(i+1)%q]);
function chord(q,u,L){
 let p=rot(q,u),c=gcd(q,u),R=[];
 for(let i=0;i<c-1;i++){const e=[i,i+1];append(p,e);R.push(e)}
 const E=R.reverse().concat(L),at=Array.from({length:q},()=>[]),pos=E.map(()=>[]);
 for(let i=E.length-1;i>=0;i--)for(const x of E[i])at[x].push(i);
 let t=0;
 for(let z=0,j=0;j<q;j++,z=p[z])for(const i of at[z])pos[i].push(t++);
 let a=pos.map(([l,r],i)=>pos.reduce((w,[s,t],j)=>((l<s&&s<r)!=(l<t&&t<r))?w|(1n<<BigInt(j)):w,0n));
 let rank=0;
 for(let j=0;j<a.length;j++){let b=1n<<BigInt(j),i=rank;while(i<a.length&&!(a[i]&b))i++;if(i===a.length)continue;[a[i],a[rank]]=[a[rank],a[i]];for(i=rank+1;i<a.length;i++)if(a[i]&b)a[i]^=a[rank];rank++}
 return 1+a.length-rank;
}
const choose=(n,k)=>{if(k<0||n<k)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v};
function fast(q){let M=[];for(let m=0;m<2**q;m++){let used=new Set,L=[];for(const [i,j] of edges(q))if(m>>i&1){if(used.has(i)||used.has(j)){L=null;break}used.add(i);used.add(j);L.push([i,j])}if(L)M.push(L)}return M}
let nPair=0,nFull=0,nChord=0,seed=0x24f0,nxt=d=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%d};
for(let q=3;q<=14;q++)for(let u=1;u<q;u++)if(gcd(q,u)===1){
 const v=rot(q,0).find(i=>i*u%q===1),m=Math.min(v,q-v);
 for(let B=1;B<=4;B++){
 let count=0;for(let a=0;a<B;a++)for(let b=a;b<B;b++)for(let i=0;i<q;i++)for(let j=a===b?i+1:0;j<q;j++){
   if(a===b&&([1,q-1].includes(j-i)))continue;
   let P=rot(q,u);append(P,[i,(i+1)%q]);append(P,[j,(j+1)%q]);count+=cycles(P)===1;
 }if(count!==q*(B*(m-1)+choose(B,2)*(2*m)))throw [q,u,B,count];nPair++;
 }
}
for(let q=3;q<=8;q++)for(const u of [1,q-1]){
 const M=fast(q),h=Array(q+1).fill(0);for(const A of M)for(const B of M){let P=rot(q,u);for(const e of A.concat(B))append(P,e);if(cycles(P)===1)h[A.length+B.length]++;nFull++}
 const H=Array(q+1).fill(0);
 function walk(a){if(a.length===q){for(let i=0;i<q;i++){let x=a[i],l=a[(i+q-1)%q],r=a[(i+1)%q];if(x===1&&r!==2||x===2&&l!==1||x===3&&(l!==0||r!==0))return;}H[a.reduce((s,x)=>s+(x===3?2:x===0?0:1),0)]++;return;}
 for(let i=0;i<4;i++)walk(a.concat(i))}
 walk([]); for(let k=0;k<=q;k++)if(H[k]!==h[k])throw [q,u,k,H[k],h[k]];
}
for(let q=3;q<=30;q++)for(let j=0;j<30;j++){
 const u=nxt(q),L=Array.from({length:nxt(18)},()=>edges(q)[nxt(q)]);
 let P=rot(q,u);for(const e of L)append(P,e);
 if(cycles(P)!==chord(q,u,L))throw [q,u,L,cycles(P),chord(q,u,L)];nChord++;
}
return {nPair,nFull,nChord};
}
console.log(check());
```

Scope: these are layer-cycle results, not a proof that all Chan–Pak Hamilton-path targets occur.
