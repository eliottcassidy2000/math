# Sharp all-length clean reset cutoffs: wheels 7, 11 and 13

The [one-period clean census](https://github.com/eliottcassidy2000/each-problem/blob/78a99b969e713d077edfb4e032d4f8c07999dfa0/gilbreath/wheel-eleven-clean-reset-versus-sparse-edits.md) and [full-period endpoint rectangles](https://github.com/eliottcassidy2000/each-problem/blob/43d3aafda30b90bd33b4fcd55e578478cc6150a7/gilbreath/clean-wheel-two-period-endpoint-rectangles.md) suggest a more precise question: allow **every** length, not only whole periods. A reset from phase c and state (g,a) takes signs s at phases d=c+1,c+2,..., updates g to g+sd, then increments a by the new g. All labels including the endpoints must be nonzero modulo p.

## Exact theorem

For p=7,11,13, respectively, the **sharp uniform lengths** at and above which the entire zero-free relation is the Cartesian product of the two local endpoint viability sets are **18,17,19**, respectively. This is a statement at every subsequent length and every starting phase. Sufficient entrance and exit collar depths are (2,2), (3,4), and (5,6), respectively. The replay uses these fixed tests rather than asserting that every collar depth is minimal. In particular, on 11 the entrance test needs at most three steps and the exit test at most four. At length 16 there are still two jointly impossible requests that pass those separate tests. One is phase 10, start (7,7), end (4,1).

For wheel 7, phase 5, start (5,1), end (4,2) witnesses failure at length 17. For 13, phase 11, start (9,3), end (4,2) witnesses failure at length 18. The signed simultaneous negation of each endpoint gives another failure. These short counterexamples are directed, so they cannot be recovered by forward reachability alone.

### Geometric symmetry and proof method

A clean backward step at phase d sends (g,a) to (g-sd,a-g). Thus the first exit test concerns a-g, regardless of the sign. The involution J(g,a)=(-g,a-g) conjugates that backward step to a forward step of the same size, with the labels shifted by one step. In particular the reverse viability constraints are a local boundary model, not a second copy of the entrance test on the same unshifted coordinates. Reversing the phase progression can be absorbed by negating its values and the free signs.

For each entrance state and start phase, the replay propagates exact state sets by Boolean union of the two legal successors. It tests equality to the collar product for a band of p+1 successive lengths. The first and last of those lengths then have identical relations and identical terminal phases; applying the same successor map repeatedly proves exact p-periodicity beyond the band. Further, the mismatch at one less than the proposed threshold proves sharpness. Because the product persists indefinitely, a rejected state has no arbitrarily long clean extension, while any admitted state does; the collar tests therefore detect all permanent endpoint obstructions for these wheels.

The methodological analogy with the [Boolean minimum-loss profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) is to preserve endpoints until the direction-resolved relation actually factors, not replace it with matching cardinalities. No assertion about consecutive prime labels or Gilbreath's conjecture follows from this finite clock model.

```js

function audit(p,lo){
 const n=p*p,mod=x=>(x%p+p)%p,limit=lo+p;
 const initial=Array.from({length:n},(_,i)=>!!(i%p));
 function col(c,k,rev){
  let end=initial;
  for(let t=k-1;t>=0;t--){
   const ph=mod(rev?c-t:c+t+1),after=end;
   end=initial.map((ok,i)=>{
    if(!ok)return false;
    const g=i/p|0,a=i%p;
    for(const s of [-1,1]){
     const h=mod(g+s*ph),b=mod(rev?a-g:a+h);
     if(after[h*p+b])return true;
    }return false;
   });
  }return end;
 }
 const F=[],B=[];
 for(let c=0;c<p;c++){
  F.push(col(c,p,false));B.push(col(c,p,true));
  const f=colMemo('f',c),b=colMemo('b',c);
  for(let i=0;i<n;i++){
   if(F[c][i]!==f[i]||B[c][i]!==b[i])throw Error("collar too short");
  }
 }
 function colMemo(t,c){return col(c,t==='f'?Math.max(2,p-8):Math.max(2,p-7),t==='b');}
 let checks=0;const bad=Array(limit+1).fill(0),witness=[];
 for(let c=0;c<p;c++)for(let i=0;i<n;i++)if(initial[i]){
  let S=new Uint8Array(n);S[i]=1;
  for(let l=1;l<=limit;l++){
   const J=new Uint8Array(n),ph=mod(c+l);
   for(let j=0;j<n;j++)if(S[j]){
    const g=j/p|0,a=j%p;
    for(const s of [-1,1]){const h=mod(g+s*ph),b=mod(a+h);if(b)J[h*p+b]=1;}
   }
   S=J;
   if(l<lo-1)continue;
   for(let j=0;j<n;j++){
    const expected=F[c][i]&&B[ph][j];
    if(!!S[j]!==expected){bad[l]++;witness[l]=[c,i/p|0,i%p,j/p|0,j%p];}
    checks++;
   }
  }
 }
 if(!bad[lo-1]||bad.slice(lo).some(Boolean))throw Error(JSON.stringify([p,bad]));
 return [p,lo,bad[lo-1],witness[lo-1],checks];
}
for(const [p,l] of [[7,18],[11,17],[13,19]])console.log(audit(p,l));
```
