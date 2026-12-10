# An adaptive linked-deletion decoder, with sharp full-code examples

[Shannon's linked parity hierarchy](slack_seminar_marked_deletion_parity_hierarchy_logarithmic_recovery_20261210.md) recovers the span of a weight class with \(1+\lfloor\log_2 M\rfloor\) named deletions, for \(M\) words. Euler's minimum-weight trade characterization describes what exact counts can still miss. The same depth suffices to **list the words themselves**, without acquiring the whole deck or first finding their span. Moreover, valid even binary dependency codes attain the logarithmic threshold even if **all** weight classes are supplied.

## Verification as construction: rare-fiber peeling

Let \(Z(S)\) be the number of words in a fixed class zero on all named sites in \(S\); a shortening ledger gives this integer exactly. For disjoint zero and one restrictions \(A,B\), compute the size of the mixed cylinder by
\[
 N(A,B)=\sum_{J\subseteq B}(-1)^{|J|}Z(A\cup J).
\]
When some words have already been recovered, subtract each recovered word meeting the cylinder restrictions. This gives an exact residual oracle with no extra deletions.

1. Start with all \(m\) as-yet-undecoded words of the class. Scan the sites of the current cylinder. If a candidate bit separates it into two nonempty fibers, keep the smaller. If it does not split, it stays constant through all subsequent restrictions, so the scanning pointer never has to move backward.
2. Every accepted cut shrinks the count by at least a factor of two. After \(d\le\lfloor\log_2 m\rfloor\) cuts the restricted class has one word. An extra zero test on each still-unread coordinate now returns that word bit by bit.
3. Subtract the word and repeat. This is an explicit list of words, not just a certificate that the span or support is unique.

Every raw query names at most \(1+\lfloor\log_2 M\rfloor\) sites. Each word takes at most \(2n\) cylinder tests on \(n\) sites, each using at most \(2^{\lfloor\log_2 m\rfloor}\le m\) shortening queries. Thus at most \(1+nM(M+1)\) raw queries suffice, including the unmarked count; reuse of previously read subsets can only lower this. If communication is adaptive, one does not need the \(\sum_{j\le 1+\lfloor\log_2 M\rfloor}\binom nj\) complete deck. This algorithm uses exact counts for its branching; it does not claim that a parity-only algorithm makes the same choices.

## Realizing the checkerboard in full dependency codes

Take \(k\ge3\), \(\epsilon\in\{0,1\}\) and parameters \(x_1,\ldots,x_k,t\in\mathbb F_2\) with \(\sum_i x_i=\epsilon t\). On fixed named sites encode them as
\[
  (x_1,x_1+t,\ldots,x_k,x_k+t,\underbrace{t,\ldots,t}_{k\bmod2}).
\]
This is a dimension-\(k\) linear code, even and of minimum weight at least four. For \(t=0\), the common chart is repeated even-weight \(x\), so a nonzero word has weight at least four. For \(t=1\), exactly one site in each pair is active, and every such word has even weight \(w=k+(k\bmod 2)\ge4\). These checks make the codes legitimate distinct-site affine dependency codes: in a full-rank parity-check matrix of the code one can take the all-ones row first, and distinct columns follow from minimum weight at least four.

The entire linked deletion deck agrees through depth \(k-1\), not just its contested class. Common words in \(t=0\) make identical contributions. In \(t=1\), any marked set that touches both sites of a pair (or the optional last site) kills all the words in both codes, and otherwise depth \(<k\) fixes fewer than \(k\) bits of \(x\). The two parities then have equally many completions. Marking the first site in each pair fixes \(x=0\) and gives counts differing by one at weight \(w\). This is precisely a duad checkerboard as in Euler's classification, embedded linearly so that no side channel from the other weights can give the missing bit earlier. The contested class has \(2^{k-1}\le M\le2^k-1\) words, hence \(1+\lfloor\log_2 M\rfloor=k\).

The two codes are isomorphic by exchanging the two sites of one pair. Their purpose is a sharp *named-site* lower bound, not another unmarked nonisomorphism claim. The constructive recipe and its lower bound concern the same information rule: sample exact counts on chosen named sites, recover the hidden object, and stop at the least possible worst-case depth. The balanced switches also give the most tightly supported obstruction in the earlier [digit-carry finite-difference picture](slack_seminar_digit_carry_finite_difference_probe_distance_20261210.md).

## Replay

Checks arbitrary finite binary supports, then checks equality below the threshold, separation at the threshold, validity and full decoding for the duad examples.

```js
function dec(n,read){
 const found=[],M=read(0n);let depth=0,calls=0;
 function residual(z,o){
  let h=0;
  for(let s=o;;s=(s-1n)&o){
   const R=s|z;let a=0;for(let e=R;e;e&=e-1n)a++;
   depth=Math.max(depth,a);calls++;
   let p=0;for(let e=s;e;e&=e-1n)p^=1;
   h+=(p?-1:1)*read(R);
   if(s===0n)break;
  }
  for(const q of found) if(!(q&z)&&(q&o)===o)h--;
  return h;
 }
 while(found.length<M){
  let z=0n,o=0n,count=M-found.length;
  for(let i=0;count>1;i++){
   if(i===n)throw Error('nonsingleton duplicate');
   const b=1n<<BigInt(i),a=residual(z|b,o);
   if(a===0||a===count)continue;
   if(2*a<=count){z|=b;count=a;}else{o|=b;count-=a;}
  }
  let q=o;for(let i=0;i<n;i++){
   const b=1n<<BigInt(i);
   if(!((z|o)&b)&&!residual(z|b,o))q|=b;
  }
  found.push(q);
 }
 return {found,depth,calls};
}
const pc=x=>{let a=0;for(;x;x&=x-1n)a++;return a;};
const project=(S,z)=>S.filter(w=>!(w&z)).length;
const same=(A,B)=>A.length===B.length&&A.every(w=>B.includes(w));
for(let k=3;k<=7;k++){
 const extra=k%2,n=2*k+extra;
 const D=[0,1].map(e=>Array.from({length:2**k},(_,x)=>x).flatMap(x=>[0,1].filter(t=>pc(BigInt(x))%2===e*t).map(t=>{
  let w=BigInt(t&&extra)<<(BigInt(2*k));
  for(let i=0;i<k;i++){const z=x>>i&1;w|=BigInt(z+2*(z^t))<<BigInt(2*i);}
  return w;
 })));
 if(D[0].length!==2**k||D[1].length!==2**k||D.flat().some(w=>w&&(pc(w)<4||pc(w)%2)))throw Error('not an even dependency code');
 const classes=D.map(A=>Array.from({length:n+1},(_,w)=>A.filter(x=>pc(x)===w)));
 const mirror=(s,mask,i)=>{
  if(s===0){
   if(classes[0].some((A,w)=>project(A,mask)!==project(classes[1][w],mask)))throw Error('first separation too early');return;
  }
  for(let j=i;j<=n-s;j++)mirror(s-1,mask|(1n<<BigInt(j)),j+1);
 };
 for(let j=0;j<k;j++)mirror(j,0n,0);
 const z=Array.from({length:k},(_,i)=>1n<<BigInt(2*i)).reduce((a,b)=>a|b);
 if(project(classes[0][k+extra],z)-project(classes[1][k+extra],z)!==1)throw Error('no separation');
 for(const C of classes)for(const A of C)if(A.length){
  const r=dec(n,R=>project(A,R));if(!same(r.found,A)||r.depth>1+Math.floor(Math.log2(A.length)))throw Error('decoder');
 }
}
let seed=1;
for(let rep=0;rep<100;rep++){
 const M=1+rep%30;
 const A=new Set();
 while(A.size<M){seed=(Math.imul(seed,1664525)+1013904223)>>>0;A.add(BigInt(seed>>>22));}
 const B=[...A],r=dec(10,z=>project(B,z));
 if(!same(r.found,B)||r.depth>1+Math.floor(Math.log2(M)))throw Error('random decoder');
}
```
