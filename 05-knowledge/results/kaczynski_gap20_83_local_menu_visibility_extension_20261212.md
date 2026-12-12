# Prime 83 accounts for all seven new maximum B1-only supports

In [Euler's visibility spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797072411185849) the B1-only profile has 38 maximal supports instead of 31. All seven genuinely new supports come from **one local rule** in the original 200-site exchange graph. Start with one of its seven supports omitting offset 504. In the omission set, replace
\[
\{504\}\longmapsto\{456,1120\}.
\]
This adds precisely the required missing B0/B2 menu site 1120. At prime 83 it replaces the singleton residue class 6 of the common universe by residue class 41. **Every other missing-residue set through 89 is unchanged.** In actual start coordinates the changed forced residue is \(-6\mapsto-41\).

## Exchange graph and the role of the missing menu site

The ordinary 31 supports become B1-only by deleting 1120 directly from the support. Their [structural core classification](https://github.com/eliottcassidy2000/math/commit/db99a7a441e3c2d550ea52b0f2efc552f77a48f4) becomes visible again when the seventh left choice is included: add 456 as a fifth left vertex of \(K_{4,6}\), attached to all six right vertices and to no pendant vertex. The old \(K_5\) gains the single new choice 456. Thus the exact maximum exchange graph for B1 alone is
\[
K_6\quad\sqcup\quad L(K_{5,6}\text{ with the same two pendent edges}).
\]
The common new fixed omission 1120 does not affect swap adjacency. If one also fixes which A voice is visible, delete the other A site from every listed support; Euler's count of 38 for each A choice then implies the same graph by heredity and exhaustion. The extra column is enabled at 83, not by a change at the prime-61 bridge between the two components.

## The seven new supports are sealed without extra guards

Every unmarked even offset in the span is excluded by a singleton missing residue at some prime at most 89 for each of the seven new supports. This includes the new omissions 456 and 1120 together, forced by 83. Thus **if** all 199 marked sites of one of these seven sets are prime beyond the small-prime exceptions, no extra skipped prime can occur. In contrast, each of the 31 inherited supports extends to an admissible 200-site one by putting back 1120. This is a real distinction between a maximal support in the exact menu profile and a maximal support without fixing the profile.

Under the 199-tuple Hardy–Littlewood asymptotic (and the 200-tuple asymptotic to discard intervening primes in the inherited cases), the seven sealed supports carry **23.372497%** of the leading weight for this profile with both A voices retained, compared with \(7/38\) under uniform sampling. This ratio is computed from the allowed-residue products through 737, after which all normalizing factors and tails are common. The statement is conditional and does not assert occurrence.

## Exact replay

Generate the twelve gap-20 words in alternating forward/reverse order as in [the witness bank](https://github.com/eliottcassidy2000/math/blob/527704a0a41686aa37d6d697bbac6bf0c87501b7/05-knowledge/results/hadamard_gilbreath_gap20_depth122_prime_exclusion_20261212.md). Start from the common universe after removing residues at the fourteen forced odd primes. The enumeration below chooses one class to omit for each active prime and extends the resulting unions to the appropriate size. In particular it checks all 38 supports and the seven substitutions, and not just one example. The exponentiation or logarithm of any prime-density heuristic is not used in the finite certificate.


```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};
(()=>{
const {P,A}=data;
const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};

function omissions(S,k){
 const M=mask(S),free=bit.filter(x=>!(x&M)),G=P.filter(p=>p>2).map(p=>{
  const v=new Set(S.map(x=>x%p));
  return Array.from({length:p},(_,i)=>i).filter(i=>!v.has(i)).map(r=>mask(U.filter(x=>x%p===r)));
 }).filter(a=>a.every(Boolean));
 const C=Array.from({length:k+1},()=>new Set());
 function visit(j,s){const h=count(s);if(h>k)return;if(j===G.length){C[h].add(s);return;}for(const x of G[j])visit(j+1,s|x);}
 visit(0,0n);
 const D=new Set(C[k]);if(k===9)for(const a of C[8])for(const x of free)if(!(a&x))D.add(a|x);
 if(C.slice(0,8).some(s=>s.size))throw Error("below the maximum");
 return D;
}
const bitAt=x=>bit[U.indexOf(x/2)],old=omissions(union,8),one=bitAt(1120),move=bitAt(456),left=bitAt(504);
const test=[526,550,1080,1084,1128].map(bitAt).reduce((a,b)=>a|b,0n);
const prof=[...omissions(X[1],9)].filter(m=>m&one&&!(m&test));
const seven=prof.filter(m=>!old.has(m^one));
if(old.size!==31||prof.length!==38||seven.length!==7)throw Error("profile census");
const T=m=>U.filter((_,i)=>!(m&bit[i])).map(x=>2*x);
const holes=(a,p)=>{const z=new Set(a.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!z.has(i));};
for(const b of seven){
 if(!(b&move))throw Error("new site");
 const a=(b^one^move)|left;if(!old.has(a))throw Error("inverse substitution");
 const S=T(a),V=T(b);
 const ds=P.filter(p=>p<=89).flatMap(p=>{const l=holes(S,p),r=holes(V,p);return l.join()===r.join()?[]:[[p,l,r]];});
 if(JSON.stringify(ds)!=="[[83,[6],[41]]]")throw Error("prime shift");
 const gs=P.filter(p=>p<=89).flatMap(p=>{const r=holes(V,p);return r.length===1?[[p,r[0]]]:[];});
 for(let x=0;x<=1474;x+=2)if(!V.includes(x)&&!gs.some(([p,r])=>x%p===r))throw Error("unprotected omission");
}
const H=m=>{const v=T(m);return P.reduce((s,p)=>s*BigInt(holes(v,p).length),1n);};
const all=prof.reduce((s,m)=>s+H(m),0n),part=seven.reduce((s,m)=>s+H(m),0n);
if(part*100000000n/all!==23372497n)throw Error("conditional weight");
})();
```
