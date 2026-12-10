# Full even-rank carry boards without a reserve coordinate

**Finite-exact result.** There are lifts of *all* nonzero binary projective columns of ranks 4, 6, 8 and 10 into the same number of coordinates mod 4 such that every three-column kernel is even. Thus no visible points need be discarded (contrast [the spread puncture](https://app.slack.com/archives/C0CR5PHT4LR/p1796923587425989) and follow-up in the seminar), and no reserve coordinate or reserve prime is needed (contrast [Euler's trace-hyperplane construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796923587425989)). At rank 4 the two cyclotomic fields use 26 marks, hide C4^11 versus C2^11, and exactly 213 of the 1,365 projective four-point cuts see a difference. At rank 6 there are 3,911 detecting four-point cuts for the particular lift below. These are explicit certified ranks, not a uniform existence theorem.

## A two-value avoidance condition

Write the even-rank binary space as F×F_2, where F=F_(2^k) and k is odd. Use Teichmüller coordinates in the first component and write [x] in a fixed k-dimensional mod-4 basis. The following lift uses a function h:F→F:
```
L(x,0)=([x],0),           L(x,1)=([x]+2[√h(x)],1).
```
A binary line with last coordinates all zero already has nonzero Witt carry off the line's span by the [odd-rank calculation](https://github.com/eliottcassidy2000/math/commit/f695a609ed7171c2b17f7cdc6d9ff4f599acbd3b). Every other line has points (x,1),(y,1),(x+y,0), x≠y, with a last-coordinate carry of 1. Its field-coordinate carry is x+y+√(xy)+√h(x)+√h(y). A vector with last-coordinate carry 1 lies in the line span only when its field coordinate is x or y. Squaring the resulting forbidden equalities gives the following exact criterion:
```
h(x)+h(y) ∉ { x(x+y), y(x+y) } for every x≠y.
```
There are only two forbidden values on every pair. The solver below repairs conflicts, but the proof of the claimed finite examples is independent of the solver heuristic: replay exhausts every pair inequality for the returned table. For k=3 one can also use h=[0,2,2,2,1,2,4,1] with the field polynomial X³+X+1.

## Arithmetic and four-mark tests

Put n=k+1, m=2^n−1, s=m−n. The matrix H of these columns maps (Z/4)^m onto (Z/4)^n, since its reduction includes every nonzero point. The same split-kernel comparison as on the odd board, (H;0) versus (H;2B) with s common external basis columns, gives equal degrees through three marked deletions and equal discriminants through two deletions. The whole projective cut gives C4^s versus C2^s. No row beyond the original n is used to lift H. A detecting four-point cut always exists: the last-coordinate-zero hyperplane contains the odd-rank example and its detecting cuts.

For the four-point census, an independent four-set cannot detect; a dependent four-set has binary rank three. Its unique binary relation is supported either on a projective line or on all four points. Such a relation lifts mod 4 exactly if its carry lies in the binary span of the four points. In the replay, its field-coordinate carry is √(Σ x_i x_j)+Σ_(b_i=1)√h(x_i); its last-coordinate carry is half the number of last-coordinate ones, modulo 2. Each line has precisely four detecting extensions (the coset of its span given by its carry), giving 140 at rank 4 and 2,604 at rank 6. The exact circuit counts for the specific tables are 73 and 1,307, respectively. The same arithmetic construction uses primes 1 mod 8 and preserves the full small-deletion discriminants, not just the support.

## Complete deterministic replay
~~~js
function build(q,red,seed=20261210){
let rng=seed|0;const rand=n=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return (rng>>>0)%n;};
const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&q)a^=red;}return r;};
const T=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>[mul(i,i^j),mul(j,i^j)]));
const bad=(i,j,a,b)=>((a^b)===T[i][j][0]||(a^b)===T[i][j][1]);
for(let rep=0;rep<20;rep++){
 const h=Array.from({length:q},(_,i)=>i?rand(q):0);
 let hits=Array.from({length:q},(_,i)=>h.reduce((v,b,j)=>v+(i!==j&&bad(i,j,h[i],b)?1:0),0));
 for(let step=0;step<300*q;step++){
   const I=[];for(let i=1;i<q;i++)if(hits[i])I.push(i);
   if(!I.length)return {h,rep,step};
   const i=I[rand(I.length)];let v=q,A=[];
   for(let a=0;a<q;a++){
    let k=0;for(let j=0;j<q;j++)if(j!==i&&bad(i,j,a,h[j])){if(++k>v)break;}
    if(k<v){v=k;A=[];}if(k===v)A.push(a);
   }
   const alt=A.filter(a=>a!==h[i]);const a=(alt.length?alt:A)[rand(alt.length||A.length)];
   for(let j=0;j<q;j++)if(j!==i)hits[j]+=Number(bad(i,j,a,h[j]))-Number(bad(i,j,h[i],h[j]));
   hits[i]=v;h[i]=a;
 }
}
};
function count(q,red,h){
const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&q)a^=red;}return r;};
const root=Array(q);for(let i=0;i<q;i++)root[mul(i,i)]=i;const n=2*q-1;
const carry=S=>{let p=0,t=0,bits=0;for(let i=0;i<S.length;i++){const x=S[i]%q,b=(S[i]>=q);if(b){bits++;t^=root[h[x]];}for(let j=0;j<i;j++)p^=mul(x,S[j]%q);}return (root[p]^t)+q*((bits/2)%2);};
const span=(S,x)=>{let A=[0];for(const y of S)A=A.concat(A.map(z=>z^y));return A.includes(x);};
let lines=0,circs=0;
for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++){let c=a^b;if(c>b){const S=[a,b,c],v=carry(S);if(span(S,v))throw Error("three-cut leak");for(let d=1;d<=n;d++)if(!S.includes(d)&&span([...S,d],v))lines++;}
for(let c=b+1;c<=n;c++){const d=a^b^c;if(d>c){const S=[a,b,c,d];if(span(S,carry(S)))circs++;}}}
return [lines,circs];}

for(const [q,red] of [[8,11],[32,37],[128,131],[512,529]]){
 const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&q)a^=red;}return r;};
 for(let a=1;a<q;a++){
  let u=1,b=a;for(let e=q-1;e;e>>=1){if(e&1)u=mul(u,b);b=mul(b,b);}
  if(u!==1)throw Error("not a field");
 }
 const {h}=build(q,red);
 for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){
  const z=h[x]^h[y];if(z===mul(x,x^y)||z===mul(y,x^y))throw Error("bad table");
 }
 if(q<=32){
  const a=count(q,red,h), expected=q===8?[140,73]:[2604,1307];
  if(JSON.stringify(a)!==JSON.stringify(expected))throw Error(a);
 }
}
~~~
