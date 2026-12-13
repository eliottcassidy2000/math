# Adaptive affine-flat recovery at the detection bound plus k

Fix the known baseline whose bad pairs lie within the cosets of K⊆F₂^n. A single nonzero transverse covector (one vanishing on K) may edit one named row, or the board may be unchanged. A query is the number of bad pairs in a named affine k-flat, read modulo 3 or as an exact integer.

For four-point probes (k=2) and the three-bit quotient, the exact deterministic worst-case **recovery** budget is **q/2+2 for every q=2^n≥16**, where q is the number of rows. For q=8 the exact answer is **9**, obtained by exhaustive decision-tree enumeration. Compare the [q/2 detection budget for up to two edits](https://github.com/eliottcassidy2000/math/blob/81964813e032dbcf6b245569055c3dc4d0d6b96b/research/additive-seam-exact-flat-probe-detection-transverse-edits.md) and the [fixed single-edit recovery bounds](https://github.com/eliottcassidy2000/math/blob/d5ce8dcf58f812b8af1f0eb257868921d5516443/research/additive-seam-four-point-trit-single-edit-recovery.md). The q/2+2 bound is adaptive.

More generally, let k≥2 and d=codim K=(r−1)k+1 with r≥2. If dim K≥k−1 and q/2^k≥d, the exact budget is
```
                     r q/2^k + k.
```
A single edit changes a probe total by 2^(k−1) exactly when the flat contains its row and the form is nonzero on the direction subspace; otherwise it changes by zero. This never loses a distinction modulo 3. Thus each query has at most **two** outcomes in this recovery problem, even when all integer totals are returned.

## Lower bound: the last missing incidences represent distinct alternatives

Write m=r q/2^k. Follow the all-unchanged transcript through m−1 queries. It must last at least that long by the incidence lower bound for detection. For a row seen by j<r of these probes, at most jk quotient directions have been tested there, so at least 2^(d−jk)−1 possible edit forms remain. This is at least r−j. Summing the incidence deficits, at least rq−(m−1)2^k=2^k distinct nonzero edits are still possible, in addition to the unchanged board. Hence k further binary answers cannot suffice. The total is at least m+k.

## Upper bound: convert a positive flat to a location code

Choose a quotient basis, grouped into r−1 blocks of k and a final singleton. Take clean lifts U_j of the k-blocks meeting K in zero, and query the parallel class of each U_j in order. If every such probe is unchanged, the only possible nonzero form is the one on the final basis coordinate.

If an early probe P is positive, it is part of one class U_j. For each of its k coordinate hyperplanes H in the direction U_j, choose one fixed affine side inside P (an affine (k−1)-flat parallel to H). Extend that side to a new affine k-flat whose quotient image is still the whole image of U_j but that meets P in just the chosen side. Explicitly, append the missing generator of U_j plus a nonzero vector of K instead of the generator itself. Its image has not changed, while its kernel displacement makes the intersection exactly the side. Because the form is already known to be nonzero on U_j, the new query is positive precisely when the edited row belongs to that side. The k membership bits locate it. Then d rank-one-quotient flats through that row test the d form coordinates: add k−1 independent kernel vectors to each lifted basis direction. Even if the positive early probe was last in its class, the budget is at most (r−1)q/2^k+k+d≤m+k.

For the final class use a direction W spanned by the last quotient vector and k−1 kernel vectors. After a positive flat there, the form is already known and is nonzero on W. Choose k independent coordinate functionals on W, none equal to the restriction of that form. Such a basis exists: if an initial basis contains the prohibited functional, add another basis element to it. The kernel of each chosen functional is an affine-side direction on which the known form is nonzero. Extend a selected side as above to a probe meeting the original flat in that side (any direction outside W suffices). The k answers locate the row. If every final-class flat is unchanged, output the unchanged board. The total is at most m+k.

The q=8 special case has no nonzero kernel vector for the auxiliary reads. The replay includes all 57 hypotheses and all 14 named planes and minimizes the worst-case depth over the exact binary splits.

## Replay

An executable construction checks every row/form and the unchanged case for several k,d,n; a separate subset recursion checks the eight-row decision tree.

```js

const parity=x=>{let t=0;while(x){x&=x-1;t^=1;}return t;};
const span=B=>B.reduce((W,b)=>W.concat(W.map(x=>x^b)),[0]);
function recover(n,d,k,x,a){
 const q=1<<n,m=1<<k,h=(d-1)/k,r=h+1,K=1<<d;
 let reads=0;const ask=P=>{reads++;return a!==0&&P.includes(x)&&P.some(y=>parity((y^x)&a));};
 const lift=B=>base=>span(B).map(y=>y^base);
 function hunt(B){
  const flat=lift(B),membership=new Set(span(B));const reps=new Set();
  for(let z=0;z<q;z++) {
   if(reps.has(z))continue;
   const P=flat(z);for(const w of P)reps.add(w);
   if(ask(P))return z;
  }
  return -1;
 }
 for(let j=0;j<h;j++){
  const B=Array.from({length:k},(_,i)=>1<<(j*k+i)),base=hunt(B);
  if(base<0)continue;
  let X=base,A=0;
  for(let i=0;i<k;i++){
   const W=B.map((b,t)=>t===i?b^K:b);
   if(ask(lift(W)(base^B[i])))X^=B[i];
  }
  for(let i=0;i<d;i++){
   const W=[1<<i,...Array.from({length:k-1},(_,j)=>K<<j)];
   if(ask(lift(W)(X)))A|=1<<i;
  }
  return [X,A,reads];
 }
 const B=[1<<(d-1),...Array.from({length:k-1},(_,j)=>K<<j)],base=hunt(B);
 if(base<0)return [-1,0,reads];
 const coords=span(B),mark=[];
 for(let i=0;i<k;i++){
  const f=i===0?3:(1<<i);
  const half=coords.filter((_,j)=>parity(j&f)).map(u=>u^base);
  mark.push(ask(half.concat(half.map(u=>u^1))));
 }
 const index=coords.findIndex((_,j)=>mark.every((bit,i)=>bit===!!parity(j&(i===0?3:1<<i))));
 return [base^coords[index],1<<(d-1),reads];
}
for(const [n,d,k] of [[4,3,2],[5,3,2],[6,3,2],[6,4,3],[6,5,2]]){
 const q=1<<n,r=(d-1)/k+1,target=r*q/(1<<k)+k;
 let worst=0;
 for(let a=0;a<1<<d;a++)for(let x=0;x<(a?q:1);x++){
  const [X,A,t]=recover(n,d,k,x,a);
  if(X!==(a?x:-1)||A!==a||t>target)throw Error([n,d,k,a,x,X,A,t,target]);
  worst=Math.max(worst,t);
 }
 if(worst!==target)throw Error([n,d,k,worst,target]);
}

const par=x=>(0x6996>>x)&1;const states=[[-1,0]];
for(let x=0;x<8;x++)for(let a=1;a<8;a++)states.push([x,a]);
const cuts=[];for(let b=1;b<8;b++)for(let c=0;c<2;c++)cuts.push(states.reduce((s,[x,a],i)=>s|((x>=0&&par(x&b)===c&&a!==b)?1n<<BigInt(i):0n),0n));
const full=(1n<<BigInt(states.length))-1n,memo=new Map();
function d(S){
 if((S&(S-1n))===0n)return 0; if(memo.has(S))return memo.get(S);
 let best=99;for(const Q of cuts){const L=S&Q,R=S^L;if(!L||!R)continue;best=Math.min(best,1+Math.max(d(L),d(R)));}
 memo.set(S,best);return best;
}
const depth=d(full);
if(depth!==9)throw Error([depth,memo.size]);

```
