# One wrong reply and one erasure, without rereading a parity

For a conjunction of at least three disjoint nonempty OR clauses, at least two of them nonsingleton, exact classification of every assignment on n flags takes **n+3 adaptive XORs** against one wrong reply and one erasure, with **no repeated physical mask**. This includes the [latest 20-toll menu with 24 flags](https://github.com/eliottcassidy2000/math/blob/f5c43f677dad56b3c28cdeb5c8085379a2f31cf7/research/gilbreath-five-bit-cartesian-bank-split-envelope.md), the previous [24-flag five-bit Gilbreath repair menu](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) (both 27 reads) and the 18-flag fourteen-toll menu (21 reads). It extends the [one-lie no-reread checksum](https://github.com/eliottcassidy2000/math/blob/d33efd0ea0c10d229185b91352a80c41cf6b9a53/research/gilbreath-full-adaptive-classification-no-reread-sensitive-checksum.md) and the [mixed-fault optimum with rereads](https://github.com/eliottcassidy2000/math/blob/bc8864bf674f2544664efb68b52189fcbcdea1fe/research/hardy-gilbreath-adaptive-full-classification-one-lie-odd-pass-sets.md).

## No coordinate was erased

Read all n coordinates and call the reports y. Let J be the coordinates whose individual flips would change f(y). If J is empty, return f(y). At a pass, two nonsingleton clauses give at least two insensitive coordinates, since each such clause has at most one sensitive coordinate. At a failure, every coordinate outside any one failed clause is insensitive, and at least two lie outside. When |J|=1, there are at least three outside J because n≥5.

Choose distinct nonsingleton masks Q,R,S such that all pairwise intersections are J. For |J|≥2 use Q=J and append different outside coordinates in R and S. For |J|=1 append a different outside coordinate to each of Q,R,S. Read Q first.
 
- If Q agrees with y, all surviving individual alterations are insensitive.
- If Q disagrees, the lie is spent. Every surviving nonzero alteration is in Q. Read R, or S if R is erased. Either agrees with J on the surviving unit directions, so the parity difference from y gives the decision change.
- If Q is erased, the erasure is spent. Read R. If R agrees, return f(y). If it disagrees, the lie is spent and the same argument uses S on the surviving directions inside R.

The branch uses at most three additional queries, all physically distinct.

## One coordinate was erased: shear the basis, don't reacquire the read

Suppose coordinate i was erased. Choose j from a different clause, leaving at least one nonsingleton clause untouched by both i and j. Such j exists: if i meets a nonsingleton clause, leave a second nonsingleton untouched and choose j from a third clause; if i is in a singleton, choose j from one of the two nonsingletons. Query x_i XOR x_j, not x_i, and use it as the i-th coordinate of the new basis. There is no erasure left, and the received basis word still has at most one wrong bit.

A unit basis flip translates to the original unit flip except at j, whose direction is e_i+e_j. Thus **some** insensitive direction remains: at a pass it comes from the untouched nonsingleton clause; at a fail, at least two physical coordinates lie outside a selected failed clause, so one of them is not j and still gives a unit flip. In the new basis the sensitive set J is proper. A fresh physical query is any nonzero basis mask except the already measured singleton masks and the mask {i,j}, which would reproduce the erased physical x_i.

Choose Q and R with Q∩R=J while avoiding all of those masks. If J is empty, no queries are needed. If |J|≥3, use J and J plus one outside coordinate. If |J|=2 and J≠{i,j}, do the same. If J={i,j}, append two different outside coordinates to the two masks; there are enough since n≥5. If |J|=1, append two different outside coordinates chosen so neither result is {i,j}. Now use the two-query checksum as before (the erasure is spent), for total n+3 including the replacement basis coordinate.

The lower bound is the existing odd-pass argument: erase the first query, then follow an honest branch maintaining an odd count of passing assignments until the last rank increase. Before that increase the affine fiber has two inputs with opposite answers. After taking one input's honest reply to the separating query, the other input can spend its lie there; one further query cannot distinguish them, because the honest input still has its one lie. Thus at least n+2 nonerased queries in the un-erased suffix are needed. The pass count is the product of odd integers 2^b−1 over the clause sizes b.

## Where grouping matters: a single accepted trace costs n+4

For the equality test f(x)=[x=x*] with n≥4, one wrong reply plus one erasure instead costs **n+4 without rereads**. Translate x* to zero. Erase the first query for the lower bound. In the one-lie problem, the rank argument just given forces the first n masks on the truthful accepted transcript to be independent if only n+2 reads are allowed. In those basis coordinates, after their clean answers the candidates are the center (lie unspent) and every unit neighbor (lie spent). The next mask must contain every direction, since if it missed one, a matching reply would leave both candidates indistinguishable in one further question. On the disagreement branch every candidate remains (the center could have lied on this mask). The last mask must also contain every direction, a prohibited repeat. So n+3 reads are necessary *after* the initial erasure.

For the upper bound, coordinate reports with no erasure give y. Unless the decision is constant on the radius-one star, the sensitive directions are all directions (y=0) or one direction (y at weight one). Partition coordinates into three nonempty parts, making that singleton its own part if needed. The three masks which are complements of those parts give each nonzero star direction a signature of weight two, depending only on its part. First ask total parity. When it agrees, y is true. When it disagrees, the lie is spent; at least two of the three signatures are available, and any two of their positions distinguish the center and the three parts. When total parity is erased, a lying checksum yields weight at most one from the center, while a true neighbor has already spent its lie and has weight two. Thus the three masks decide. They are not repeats of coordinates or total parity.

If a coordinate i was erased, use the same pair shear with any j≠i. The erasure is spent. If J is empty or a singleton, use the fresh two-mask construction above. If y is the accepted word, use the three complementary masks from a partition of the *basis coordinates* into parts containing i, j, and a third coordinate k respectively, with k alone, j alone, and the other coordinates in i's part. Under the shear none of the three physical masks is a singleton, the erased query, or the pair i+j: the mask containing both i and j loses j but still contains at least two flags, and the mask containing i but not j gains j and already contains k. The weight-two signatures then separate lie-spent neighbors from the center's at-most-one wrong reply. This branch also costs at most n+4. For the length-16 marked binary edge with equal endpoints and 15 free coordinates, its unique accepted or rejected extreme trace therefore costs 19 under the mixed fault, compared with 18 for robust one-lie no-reread [on that edge](https://github.com/eliottcassidy2000/math/blob/c534de380c256400828e5f63eb52cc6182971543/research/gilbreath-dyadic-edge-one-error-exact-no-reread.md).

The pivot is a change to a named query basis, not a reconstruction of the erased flag by an untrusted substitution. Neither result determines the arithmetic ascent cost or extends the actual prime cutoff.

## Replay of the disjoint-clause protocol

This tests 2,592,672 assignments and scheduled fault-position pairs, enforcing distinct physical masks.
```js
function protocol(parts,F,ask){
 const n=parts.reduce((a,b)=>a+b,0),U=(1<<n)-1,bs=Array.from({length:n},(_,i)=>1<<i);
 const block=[];let k=0;for(const p of parts){block.push(((1<<p)-1)<<k);k+=p;}
 const f=F??(x=>+block.every(b=>x&b)); let y=0,i=0,j=0;
 const parity=x=>{let p=0;while(x){p^=1;x&=x-1;}return p};
 for(const b of bs){const v=ask(b);if(v===null)i=b;else if(v)y|=b;}
 if(i){j=bs.find(j=>block.some(b=>(b&i)&&!(b&j))&&block.some(b=>!(b&(i|j))&&(b&(b-1))));
  if(!j)throw Error('missing pivot');
  if(ask(i|j)) y|=i;
 }
 const norm=u=>u^((j&&u&j)?i:0), mask=u=>u^((i&&u&i)?j:0);
 const p=u=>parity(y&u),fy=f(norm(y)),J=bs.reduce((s,b)=>s|(f(norm(y^b))===fy?0:b),0);
 if(!J)return fy;
 let Q,R,S;const O=bs.filter(b=>!(J&b));
 if(i){
  const choices=[J,...O.map(o=>J|o)].filter(u=>(u&(u-1))&&u!==(i|j));
  if(choices.length<2)throw Error('no mask');
  [Q,R]=choices;
 }else if(J&(J-1)){Q=J;R=J|O[0];S=J|O[1];}
 else{Q=J|O[0];R=J|O[1];S=J|O[2];}
 const a=ask(mask(Q));
 if(a===null){const b=ask(mask(R));return b===p(R)?fy:fy^p(S)^ask(mask(S));}
 if(a===p(Q))return fy;
 const b=ask(mask(R));return b===null?fy^p(S)^ask(mask(S)):fy^p(R)^b;
}
const parity=x=>{let p=0;while(x){p^=1;x&=x-1;}return p};
let cases=0, max=0;
for(const parts of [[1,2,2],[2,2,2],[1,1,2,3],[2,3,2,3],[1,1,1,2,3,2,3]]){
 const n=parts.reduce((a,b)=>a+b,0), blocks=[];let at=0;
 for(const p of parts){blocks.push(((1<<p)-1)<<at);at+=p;}
 for(let x=0;x<1<<n;x++)for(let E=-1;E<n+3;E++)for(let L=-1;L<n+3;L++){
  let k=0,used=new Set();const ask=m=>{
   if(!m||used.has(m))throw Error('repeated '+m);used.add(m);
   const at=k++;return at===E?null:parity(x&m)^+(at===L);
  };
  if(protocol(parts,null,ask)!==+blocks.every(b=>x&b)||k>n+3)throw Error([parts,x,E,L,k]);
  cases++;max=Math.max(max,k);
 }
}
console.log({cases,max});
```

### Equality replay

This checks 174,288 assignments and scheduled fault pairs for dimensions 4 through 9.
```js
const parity=x=>{let p=0;while(x){p^=1;x&=x-1;}return p};
function eq(n, ask) {
 const U=(1<<n)-1,B=Array.from({length:n},(_,k)=>1<<k);
 let y=0,i=0,j=0;
 for(const b of B){const a=ask(b);if(a===null)i=b;else if(a)y|=b;}
 if(i){j=B.find(b=>b!==i);if(ask(i|j))y|=i;
  if(y&&(y&(y-1)))return 0;
  if(y){
   const q=B.map(b=>b|y).filter(t=>t!==y&&t!==(i|j));
   const m=t=>t^((t&i)?j:0);
   return +(ask(m(q[0]))!==parity(y&q[0])&&ask(m(q[1]))!==parity(y&q[1]));
  }
  const k=B.find(b=>!(b&(i|j))),P=[U^j^k,j,k];
  let w=0;for(const b of P){const t=U^b;w+=ask(t^((t&i)?j:0));}return +(w<2);
 }
 if(y&&(y&(y-1)))return 0;
 const c=ask(U);
 if(c===parity(y))return +(y===0);
 const a=y||1,b=B.find(b=>b!==a),P=[a,b,U^a^b];
 const d=[];
 for(const x of P){const t=U^x,r=ask(t);d.push(r===null?null:r^parity(y&t));}
 if(c===null){const w=d.reduce((s,b)=>s+b,0);if(w<2)return +(y===0);return +(y!==0&&d[0]===0);}
 return y===0?+d.every(b=>!b):+d.every((b,k)=>b===null||b===+(k!==0));
}
let cases=0;
for(let n=4;n<=9;n++)for(let x=0;x<(1<<n);x++)for(let E=-1;E<n+4;E++)for(let L=-1;L<n+4;L++){
 let k=0,seen=new Set();const ask=m=>{if(!m||seen.has(m))throw Error("mask");seen.add(m);const t=k++;return t===E?null:parity(x&m)^+(t===L)};
 if(eq(n,ask)!==+(x===0)||k>n+4)throw Error([n,x,E,L,k]);cases++;
}
console.log(cases);
```
