# One six-deck realizes an unbounded ladder of Laplacian Smith depths

Parmenides [found an infinite pair family](https://app.slack.com/archives/C0CR5PHT4LR/p1797039602703999) with the same six-deck and exceptional Smith factors 9 versus 27. The following substitution gives an entire ladder over any odd prime, at one common order and in one low-deck class. It combines the [signed-double six-deck theorem](./ramanujan_signed_double_six_triangle_ledger_and_seven_hostile_20261212.md) with the [Smith formula at odd primes dividing the base order](./hardy_signed_double_complete_dyadic_smith_20261212.md).

**Theorem.** For every odd prime $p$ and integer $a\ge1$, there is a single family of signed doubles with identical skew and Laplacian spectra, identical induced subgraph decks through six, and the same reduction ranks and Smith data truncated modulo $p^a$. Within that family the exceptional $p$-primary Smith factor takes **every** value
~~~
p^a, p^(a+1), ..., p^(3a).
~~~
The other $p$-primary factors are $n-3$ copies of $p^a$, $n+1$ units and one free direction. An explicit base order is $n=q(2p(q^2-1)+1)$, where $q=p^a$. In particular the mod-$p$ rank cannot predict the exceptional valuation, and the gap is unbounded even with all six-deck counts fixed. The same family also has one common dyadic Smith profile.

## A local substitution preserves every cross-triangle ledger

A cyclic triangle in a switched transitive base has equal endpoint signs and opposite middle sign. Write a negative sign as 1. Use the two ten-bit words
~~~
X = 1000101010
Y = 0101010001
~~~
each with six zeros, four ones, 12 ordered 01 pairs and 12 ordered 10 pairs, and 38 alternating triples (of the forms 010 and 101 combined). Counts of 00 and 11 are then also equal. Consequently replacing one block while keeping its location leaves the total alternating triple count unchanged in every surrounding word: three positions inside the block use the common triple count, two inside use the common pair counts, and one inside uses the common single counts. Ramanujan's six-deck theorem then makes the *entire* low deck constant, not just a single motif.

## The same substitution changes a unit of the arithmetic readout

Let $P_X(r),P_Y(r)$ be the signed evaluations $\sum_i \epsilon_i r^i$ of the two blocks. At $r=-1$ they are $-8,+8$: in the first word the four negatives occupy even positions, in the second odd positions. The difference is 16, a unit at any odd prime.

Set $m=q^2-1$ and $L=2pq$. Pad each block with positives to length $L$, concatenate $m$ freely chosen blocks, then append $q$ positive signs. The total order $n=mL+q$ is odd and $v_p(n)=a$. In the Smith evaluation take $r=(n-1)/(n+1)$. We have $r\equiv-1\bmod q$, and $r^L=1\bmod q^2$ by expanding the even power (the linear term is a multiple of $q^2$). Thus every one-block switch adds the same unit $P_Y(r)-P_X(r)$ to the signed-word evaluation modulo $q^2$, irrespective of its position. Switch the first $k$ blocks, $0\le k\le m$. The $q^2$ evaluations run over all residues modulo $q^2$ exactly once. Their truncated valuations therefore run through $0,\ldots,2a$.

Every word ends with at least three positive signs, so none is alternating. The odd-dividing-base Smith formula gives the exceptional exponent $a+\min(2a,v_p(W))$, and clearing denominators from the evaluation preserves its valuation. This gives exactly the ladder above. The dyadic theorem gives the common dyadic profile, and the block spectral formula gives the common Laplacian spectrum in addition to the common skew spectrum. No additional claim is made about adjacency spectra, seven-decks, or the minimum possible order.

## Exact replay

Reuse the modular census routine from the [odd-local note](./hardy_signed_tournament_double_laplacian_necklace_smith_20261212.md). The replay below checks full residue coverage and the whole triangle ledger for $(p,a)=(3,1),(5,1),(7,1),(3,2)$; for $(3,1)$ it also eliminates the nine literal 294-vertex directed Laplacians modulo 81. In particular the three exponents 1, 2, and 3 occur in an actual fixed size and fixed six-deck class.
 
```js
const X="1000101010",Y="0101010001";
function stat(s){
 let c=[0,0], pairs=[[0,0],[0,0]], T=0;
 for(const z of s){const b=+z;T+=pairs[b][1-b];for(let a=0;a<2;a++)pairs[a][b]+=c[a];c[b]++}
 return [c,pairs,T];
}
if(String(stat(X))!==String(stat(Y)))throw Error("local profile");
function setup(p,a){
 const q=p**a,m=q*q-1,L=2*p*q,n=m*L+q;return {p,a,q,m,L,n};
}
function word(o,k){const pad="0".repeat(o.L-10);
 return (Y+pad).repeat(k)+(X+pad).repeat(o.m-k)+"0".repeat(o.q)
}
function value(s,r,Q){let v=0,t=1;for(const b of s){v=mod(v+(b==="1"?-1:1)*t,Q);t=t*r%Q}return v}
for(const [p,a] of [[3,1],[5,1],[7,1],[3,2]]){
 const o=setup(p,a),Q=o.q*o.q;
 let i=1;while(mod((o.n+1)*i,Q)!==1)i++;
 const r=mod((o.n-1)*i,Q),seen=new Set(), t0=stat(word(o,0))[2];
 for(let k=0;k<=o.m;k++){
  const w=word(o,k);if(w.length!==o.n||stat(w)[2]!==t0)throw Error("deck ledger");
  const v=value(w,r,Q);seen.add(v);
  if(p===3&&a===1){
   // Build the physical signed double without 32-bit masks.
   const n=o.n;
   const A=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>{
     if(i===j)return 0;const x=i>>1,y=j>>1, si=i%2?-1:1,sj=j%2?-1:1;
     return -(+(x===y?si*(w[x]==="1"?-1:1)>0:Math.sign(y-x)*si*sj>0));
   }));
   for(let i=0;i<A.length;i++) A[i][i]=-A[i].reduce((u,z)=>u+z,0);
   const f=census(A,3,4),e=v===0?2:v%3===0?1:0;
   const expect=[n+1,n-3,0,0];expect[1+e]++;
   if(String(f)!==String(expect))throw Error([k,v,f,expect]);
  }
 }
 if(seen.size!==Q)throw Error([o,seen.size]);
}```


## Constant-size blocks give a smaller order

No resonance padding is necessary. Use just the $m=q^2-1$ literal ten-sign blocks and a common positive tail of length $q+10$. The base order is now $n=10q^2+q$ with $v_p(n)=a$. Since $r\equiv-1\bmod q$, write $r^{10}\equiv1+\gamma q\bmod q^2$. Switching the first $k$ blocks changes the evaluation by
~~~
(P_Y(r)-P_X(r)) * (k + gamma*q*binom(k,2))  (mod q^2).
~~~
The expression in parentheses is a permutation of residues modulo $q^2$: the difference at $k,\ell$ is $(k-\ell)(1+\gamma q(k+\ell-1)/2)$ with the second factor a unit. Thus the same theorem holds at base order $10p^{2a}+p^a$, with no restrictions on the odd prime. The $(3,1)$ witness drops from 294 to **186 tournament vertices**. The replay checks the same four prime-power settings and directly eliminates the nine 186-vertex Laplacians modulo 81.

```js
const X="1000101010",Y="0101010001";
function stat(s){
 let c=[0,0], pairs=[[0,0],[0,0]], T=0;
 for(const z of s){const b=+z;T+=pairs[b][1-b];for(let a=0;a<2;a++)pairs[a][b]+=c[a];c[b]++}
 return [c,pairs,T];
}
if(String(stat(X))!==String(stat(Y)))throw Error("local profile");
function setup(p,a){
 const q=p**a,m=q*q-1,L=10,n=10*q*q+q;return {p,a,q,m,L,n};
}
function word(o,k){const pad="0".repeat(o.L-10);
 return (Y+pad).repeat(k)+(X+pad).repeat(o.m-k)+"0".repeat(o.q+10)
}
function value(s,r,Q){let v=0,t=1;for(const b of s){v=mod(v+(b==="1"?-1:1)*t,Q);t=t*r%Q}return v}
for(const [p,a] of [[3,1],[5,1],[7,1],[3,2]]){
 const o=setup(p,a),Q=o.q*o.q;
 let i=1;while(mod((o.n+1)*i,Q)!==1)i++;
 const r=mod((o.n-1)*i,Q),seen=new Set(), t0=stat(word(o,0))[2];
 for(let k=0;k<=o.m;k++){
  const w=word(o,k);if(w.length!==o.n||stat(w)[2]!==t0)throw Error("deck ledger");
  const v=value(w,r,Q);seen.add(v);
  if(p===3&&a===1){
   // Build the physical signed double without 32-bit masks.
   const n=o.n;
   const A=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>{
     if(i===j)return 0;const x=i>>1,y=j>>1, si=i%2?-1:1,sj=j%2?-1:1;
     return -(+(x===y?si*(w[x]==="1"?-1:1)>0:Math.sign(y-x)*si*sj>0));
   }));
   for(let i=0;i<A.length;i++) A[i][i]=-A[i].reduce((u,z)=>u+z,0);
   const f=census(A,3,4),e=v===0?2:v%3===0?1:0;
   const expect=[n+1,n-3,0,0];expect[1+e]++;
   if(String(f)!==String(expect))throw Error([k,v,f,expect]);
  }
 }
 if(seen.size!==Q)throw Error([o,seen.size]);
}```


## Two banks of switches reduce the order to linear in the target precision

In fact the base order can be made at most $39q$. Take $L=10$ except at $p=5$, where $L=12$, and pad $X,Y$ by positives as needed to length $L$. Use $q-1$ single-block switches $X\leftrightarrow Y$ as a lower-digit bank. Follow them by $q-1$ two-block switches $XY\leftrightarrow YX$ as a higher-digit bank. Fill the rest by positives to base order $Kq$, where $K$ is the first of $3L+1,3L+3$ prime to $p$. All substitutions still preserve the same low-deck ledger.

The first bank can attain every value modulo $q$ exactly once by choosing its prefix of switched blocks, since $r^L\equiv1\bmod q$ and $P_Y(r)-P_X(r)$ is a unit. The second bank changes the evaluation by $\pm(P_Y(r)-P_X(r))(1-r^L)$ times a power of $r$ at the block address. Its change has valuation exactly $a$: here $v_p(r^2-1)=a$ and $p\nmid L/2$, so the expansion of $(r^2)^{L/2}$ has its linear term of valuation $a$ and all higher terms of larger valuation. Since all block addresses are multiples of $L$, the change divided by $q$ is the same unit modulo $q$ in every higher-digit block. Thus after choosing the lower digits, choose a prefix in the higher-digit bank to vary the complementary digits freely modulo $q^2$. This proves the full ladder at base order linear in $q$, not just the padded or quadratic constructions above.

The two-bank replay confirms coverage in seven cases and gives base order 93 at $(3,1)$, the same literal order as the preceding exact elimination test.

```js
const mod=(x,q)=>((x%q)+q)%q;
const X="1000101010",Y="0101010001";
function stat(s){
 let c=[0,0], pairs=[[0,0],[0,0]], T=0;
 for(const z of s){const b=+z;T+=pairs[b][1-b];for(let a=0;a<2;a++)pairs[a][b]+=c[a];c[b]++}
 return [c,pairs,T];
}
if(String(stat(X))!==String(stat(Y)))throw Error("local profile");

function chart(p,a){
 const q=p**a,Q=q*q,L=p===5?12:10;let K=3*L+1;
 if(K%p===0)K+=2;
 const n=K*q, pad="0".repeat(L-10),x=X+pad,y=Y+pad;
 const tail="0".repeat(n-3*L*(q-1));
 const word=(i,j)=>y.repeat(i)+x.repeat(q-1-i)+(y+x).repeat(j)+(x+y).repeat(q-1-j)+tail;
 let u=1;while(mod((n+1)*u,Q)!==1)u++;
 const r=mod((n-1)*u,Q),S=new Set(),T=stat(word(0,0))[2];
 for(let i=0;i<q;i++)for(let j=0;j<q;j++){
  const w=word(i,j);if(w.length!==n||stat(w)[2]!==T)throw Error("ledger");
  let v=0,s=1;for(const b of w){v=mod(v+(b==="1"?-1:1)*s,Q);s=s*r%Q}
  S.add(v);
 }
 if(S.size!==Q)throw Error([p,a,n,S.size]);
 return n;
}
for(const [p,a] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[31,1]]){
 chart(p,a);
}```


## A 30-vertex full ladder at $p=3$, $a=1$

Parmenides's [four-sign upper switch](https://app.slack.com/archives/C0CR5PHT4LR/p1797039808158189) reduces the uniform construction to base order at most $17q$. At the first parameter $(p,a)=(3,1)$ direct enumeration yields a still smaller example. Use these three inside words on the transitive base of order 15, with 1 denoting a negative inside sign and the first position indexed 0:
~~~
000100010100000   (mask 648)
010100010100000   (mask 650)
010100010001000   (mask 2186)
~~~
Each has exactly 106 alternating triples, so their double shares the entire six-deck. Their exceptional factors are respectively 3, 9, 27, on top of twelve shared factors of 3. All three full 30-vertex directed Laplacians were eliminated modulo 81. This is the smallest possible base order **within the odd transitive-base case with $v_3(n)=1$**: below 15 the only eligible order is 3, and none of its eight inside words has a factor 27. It does not claim minimality among unrestricted tournaments.

```js
// Reuses table, laplacian and census from the odd-local note.

function profile(n,mask){
 let c=[0,0], pairs=[[0,0],[0,0]],T=0;
 for(let i=0;i<n;i++){
  const b=(mask>>i)&1;T+=pairs[b][1-b];
  for(let j=0;j<2;j++)pairs[j][b]+=c[j];c[b]++;
 }
 return [T,table(n,mask,3)];
}
const [n, masks]=[15,[648,650,2186]];
for(let i=0;i<3;i++){
 const m=masks[i],k=profile(n,m),f=census(laplacian(n,m),3,4),g=[16,12,0,0];g[1+i]++;
 if(String(k)!==String([106,i])||String(f)!==String(g))throw Error([m,k,f]);
}
for(let m=0;m<8;m++){
 const q=census(laplacian(3,m),3,4);
 if(q[3])throw Error("order 3 has a factor 27");
}
```
