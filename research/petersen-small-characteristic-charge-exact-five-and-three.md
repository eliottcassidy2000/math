# Petersen's marked spanning read at 2 and 3

The least number of F_p coordinates for a charge column that raises the incidence rank on every disconnected spanning support of the Petersen graph is **five at 2 and three at 3**. This fills the small-characteristic gap in [Hardy's 5/7/11 ladder](https://github.com/eliottcassidy2000/math/blob/a47839f738519dd33c9729d4ba67f3bc251e9f36/research/hardy-petersen-balanced-charge-cycle-cutoff.md). In particular the complete profile is 5,3,2,2,1 at primes 2,3,5,7,≥11, respectively (the remaining entries are Hardy's and the elementary complete-graph upper bound). The characteristic-2 and -3 exclusions are computer-assisted finite classifications with the full reproducible certificate below, not a construction of a global Frobenius comparison.

## Quotient first, then lift

Use the outer pentagon 0,…,4, the inner pentagram 5,…,9, and spokes i↔i+5. A total-zero charge works iff every bond shore has nonzero sum. For an arbitrary disconnected support, contract its components in the underlying graph; each leaf of a spanning tree of the resulting connected graph is a bond shore of the original graph. In particular if every component charge were zero, a bond shore would vanish. In the opposite direction, the support comprising the full edges on each side of a zero-sum bond fails.

Contract the five spokes: the outer and inner edges together make K5 on the five resulting names. A bond in K5 lifts to a bond of Petersen, so the five spoke sums must be total zero with no nonempty proper zero-sum sublist. In characteristic 2 with four coordinates, the first four sums are necessarily a basis: over F2 every nonzero linear relation is a nonempty subset sum. The sole normalized case is (1,2,4,8,15). In characteristic 3 with two coordinates, the first spoke sum is nonzero and can be set to (1,0) by a linear change. Enumerate the next three values; the fifth is forced. Just 90 ordered quotient patterns pass the 30 nonzero subset tests. Testing dimension four at 2 and two at 3 suffices for all smaller dimensions by linear embedding.

For each quotient pattern s, write the two charges on spoke i as zᵢ and sᵢ−zᵢ. Of the 191 distinct bonds up to complement, record each as a constant plus a signed sum of named zᵢ. Assign the five zᵢ in order; as soon as a bond is fully assigned, discard a zero. All branches are exhausted: at 2 the count of entered partial states is 19 in the sole quotient chart, and at 3 it is 156 across the 90 quotient charts. No full state survives either. Upper witnesses are [16,24,16,1,30,2,16,14,30,5] in binary dimension five and [22,18,22,13,6,19,11,24,22,14] as base-3 vectors in dimension three. The rank theorem over the finite fields uses any additive coordinate encoding; multiplicative structure in those fields is not needed for this witness.

This gives a precise failure of quotient-only geometry: the K5 chart has a spanning charge in each of the two forbidden degrees, but no marked lift to Petersen. At odd primes 5 and 7 different quotients detect costs; at 2 and 3 even an admissible five-spoke quotient needs extra internal information.

```javascript
const E=Array(10).fill(0);
const edge=(i,j)=>{E[i]|=1<<j;E[j]|=1<<i};
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,(i+2)%5+5);edge(i,i+5);}
function conn(m){let hit=m&-m, todo=hit;while(todo){const b=todo&-todo;todo^=b;const n=E[31-Math.clz32(b)]&m&~hit;hit|=n;todo|=n;}return hit===m;}
const B=Array.from({length:511},(_,i)=>i+1).filter(m=>conn(m)&&conn(1023^m));
function algebra(p,d){const q=p**d;const sum=(a,b)=>{let c=0;for(let k=1;k<q;k*=p){c+=k*((a%p+b%p)%p);a=Math.floor(a/p);b=Math.floor(b/p);}return c;};const A=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>sum(i,j)));return [q,A,A.map(v=>v.indexOf(0))];}
function exhaust(p,d){
const [q,A,N]=algebra(p,d);let quotients=0,states=0,valid=0;
function lift(s){
  quotients++;
  const C=Array.from({length:5},()=>[]);
  for(const b of B){
    let c=0, terms=[];
    for(let i=0;i<5;i++){
      const x=(b>>i)&1,y=(b>>(i+5))&1;
      if(y)c=A[c][s[i]];
      if(x!==y)terms.push([i,x-y]);
    }
    if(terms.length)C[terms[terms.length-1][0]].push([c,terms]);
    else if(c===0)throw Error("bad quotient");
  }
  let z=[];
  function go(i){
    states++; if(i===5){valid++;return;}
    for(let x=0;x<q;x++){
      z[i]=x;
      if(C[i].every(([c,ts])=>ts.reduce((t,[j,b])=>A[t][b===1?z[j]:N[z[j]]],c)!==0))go(i+1);
    }
  }
  go(0);
}
if(p===2)lift([1,2,4,8,15]);
else for(let a=1;a<q;a++)for(let b=1;b<q;b++)for(let c=1;c<q;c++){
 const s=[1,a,b,c,N[A[A[A[1][a]][b]][c]]];
 let ok=true;for(let m=1;m<31;m++){
 let t=0;for(let j=0;j<5;j++)if((m>>j)&1)t=A[t][s[j]];
 if(!t){ok=false;break;}
 }
 if(ok)lift(s);
}
return {p,d,quotients,states,valid};
}
function witness(p,d,z){
 const [q,A,N]=algebra(p,d); const t=N[z.reduce((a,w)=>A[a][w],0)];
 for(const b of B){let s=0;for(let i=0;i<9;i++)if((b>>i)&1)s=A[s][z[i]];if(!s)throw Error("bad witness");}
 return [...z,t];
}
const r=[exhaust(2,4),exhaust(3,2)];if(B.length!==191||r.some(x=>x.valid))throw Error("unexpected");
const w=[witness(2,5,[16,24,16,1,30,2,16,14,30]),witness(3,3,[22,18,22,13,6,19,11,24,22])];
console.log(JSON.stringify({r,w}));
```
