# Complete integral Smith form for coincident-shift honeycombs

The [ternary cyclic calculation](./honeycomb_ternary_cyclic_integral_smith_20261211.md) resolves the unit-length distinct-shift resonance. Here two of the three branch shifts coincide. In this regime an integral cycle basis gives the **full** critical group for every cyclic period order n and arbitrary positive chain lengths, including nonunits at every prime. No character splitting or dividing by a chain length is needed. The same method allows lengths varying along the period cycle.

Normalize the coincident shifts so the length-a chain is straight, A_i to B_i, and the parallel chains of lengths b,c go from A_i to B_(i+1). The other shift generates the cyclic period group, since the original two shifts did. Put
```
s=b+c,   q=ab+bc+ca,
d=gcd(s,b,n(a+b)),
g=gcd(s²,sb,s n(a+b),b²).
```
For n≥2 the complete list of Smith factors of the honeycomb critical group, including units if present, is
```
d, g/d, [s repeated n−2 times], n q s/g.
```
The companion triangle is just the cycle of order n with edge weight s, respecting parallel edges for n=2; its factors are s repeated n−2 times and ns. Thus the common block is literal over the integers and the other factors are explicit. For instance n=2 and (a,b,c)=(1,2,2) give honeycomb (2,2,16) and triangle (8), beyond just their differing mod-2 ranks. For n=1 the graph has three parallel paths between the two branch sites; the factors are gcd(a,b,c), q/gcd(a,b,c), and the triangle is trivial.

## Cycle presentation

Orient each chain coherently. For each i choose the local cycle going down the b chain and returning along c. Also choose the winding cycle using all a and b chains, oriented so its coefficient on every b chain is +1. These n+1 cycles form a Z-basis: once the common winding current through the a chains is subtracted, only independent b-versus-c circulations remain. Their Gram matrix in the unit-edge norm is an arrowhead:
```
 [ s I_n      b 1 ]
 [ b 1^T   n(a+b) ].
```
For clarity, the critical group is the discriminant group of this integral cycle lattice. The image of the incidence map is the lattice of zero-sum charges. Its kernel is the cycle lattice, and modding out the image of the transpose incidence gives the cut quotient, hence the voltage critical group. Pairing the integral edge lattice with the cycle lattice surjects onto the cycle dual, because the cycle lattice is primitive; its kernel is exactly the integral cut lattice, as can be seen by assigning potentials along any spanning tree. Therefore the cycle-plus-cut quotient is the stated Gram cokernel.

## All the minors that matter

For 2≤j≤n, any j-minor is zero or of one of the following forms, up to sign:
```
s^j,
b s^(j−1),
b² s^(j−2),
n(a+b)s^(j−1) − (j−1)b² s^(j−2).
```
The first two come from avoiding the special row or column. When both occur, identical local index sets give the last form. Local sets differing by one index give the third; sets differing by more force a zero determinant. Every form occurs because j≤n. Hence the j-th determinantal divisor is s^(j−2)g. The first divisor is d. The arrowhead determinant is n q s^(n−1), so successive quotients give the whole list.

## The inhomogeneous necklace

The same proof gives exact Smith factors for arbitrary lengths (a_i,b_i,c_i) along the n cells. Put s_i=b_i+c_i and C=Σ_i(a_i+b_i). Replace the scalar diagonal by diag(s_i), the vector by b_i, and the lower corner by C. For the j-th determinantal divisor take the gcd of the following four families, omitting impossible index sizes:
```
∏_(i∈S)s_i                                      |S|=j;
b_i ∏_(k∈S)s_k                                  |S|=j−1, i∉S;
b_i b_l ∏_(k∈S)s_k                              |S|=j−2, distinct i,l∉S;
C ∏_(i∈S)s_i − Σ_(i∈S) b_i² ∏_(l∈S\{i})s_l       |S|=j−1.
```
This includes j=1 and n+1. The result retains integer lengths rather than their mod-p residues; in particular the uniform p-rank patterns follow by reading the displayed integer factors at that prime. It does not claim the full integral translation action or address three distinct shifts.

## Independent reduced-Laplacian replay

The replay compares the arrowhead formulas with p-adic Smith elimination on the literal reduced Laplacian, for uniform and nonuniform chains at 2,3,5,7.

```js
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function smithP(L,p){
 const e=15,M=p**BigInt(e),mod=x=>(x%M+M)%M;
 const v=x=>{if(!x)return e;let k=0;while(x%p===0n){x/=p;k++;}return k};
 function inv(x){let y=M,a=1n,b=0n;while(y){const q=x/y;[x,y]=[y,x%y];[a,b]=[b,a-q*b];}if(x!==1n)throw Error("not unit");return mod(a);}
 L=L.map(r=>r.map(mod));const out=[];
 for(let k=0;k<L.length;k++){
  let t=e,ri=k,ci=k;
  for(let i=k;i<L.length&&t;i++)for(let j=k;j<L.length&&t;j++)if(v(L[i][j])<t){ri=i;ci=j;t=v(L[i][j]);}
  if(t===e)throw Error("precision");
  [L[k],L[ri]]=[L[ri],L[k]];for(const r of L)[r[k],r[ci]]=[r[ci],r[k]];
  const d=p**BigInt(t),u=inv(L[k][k]/d);
  for(let i=k+1;i<L.length;i++)if(L[i][k]){
   const f=mod((L[i][k]/d)*u);
   for(let j=k+1;j<L.length;j++)L[i][j]=mod(L[i][j]-f*L[k][j]);
  }
  if(t)out.push(t);
 }
 return out;
}
function lap(a,b,c){
 const n=a.length,N=a.reduce((s,x,i)=>s+x+b[i]+c[i]-1,0);
 const L=Array.from({length:N},()=>Array(N).fill(0n));let last=2*n;
 function wire(x,y){L[x][x]++;L[y][y]++;L[x][y]--;L[y][x]--;}
 function chain(j,x,y){for(let i=1;i<j;i++){wire(x,last);x=last++;}wire(x,y);}
 for(let i=0;i<n;i++){chain(a[i],i,n+i);chain(b[i],i,n+(i+1)%n);chain(c[i],i,n+(i+1)%n);}
 return L.slice(1).map(r=>r.slice(1));
}
const prod=X=>X.reduce((a,b)=>a*b,1n);
const choose=(X,k)=>k===0?[[]]:X.flatMap((x,i)=>choose(X.slice(i+1),k-1).map(a=>[x,...a]));
function divs(a,b,c){
 const n=a.length,I=Array.from({length:n},(_,i)=>i),s=b.map((x,i)=>BigInt(x+c[i])),
 B=b.map(BigInt),C=a.reduce((t,x,i)=>t+BigInt(x+b[i]),0n);
 const D=[1n];
 for(let k=1;k<=n+1;k++){
  let d=0n,term=x=>d=gcd(d,x);
  if(k<=n)for(const J of choose(I,k))term(prod(J.map(i=>s[i])));
  for(const J of choose(I,k-1)){
   const P=prod(J.map(i=>s[i]));
   for(const i of I.filter(i=>!J.includes(i)))term(B[i]*P);
   term(C*P-J.reduce((q,i)=>q+B[i]**2n*(P/s[i]),0n));
  }
  if(k>=2)for(const J of choose(I,k-2)){
   const P=prod(J.map(i=>s[i]));
   for(const [i,j] of choose(I.filter(i=>!J.includes(i)),2))term(B[i]*B[j]*P);
  }
  D.push(d);
 }
 return D.slice(1).map((d,i)=>d/D[i]);
}
let cases=0,nonuniform=0;
for(let n=2;n<=6;n++)for(let h=0;h<13;h++){
 let a=Array.from({length:n},(_,j)=>1+(h*j+2*h+1)%4),
 b=Array.from({length:n},(_,j)=>1+(h*j+h+2)%4),
 c=Array.from({length:n},(_,j)=>1+((h+2)*j+3*h)%4);
 if(h<5){a.fill(h+1);b.fill((h%3)+1);c.fill((2*h%5)+1);}
 const E=divs(a,b,c),L=lap(a,b,c);
 if(h<5){
  const [A,B,C]=[a[0],b[0],c[0]].map(BigInt),s=B+C,f1=gcd(gcd(s,B),BigInt(n)*(A+B)),
  g2=gcd(gcd(s*s,s*B),gcd(s*BigInt(n)*(A+B),B*B));
  const F=[f1,g2/f1,...Array(n-2).fill(s),BigInt(n)*(A*B+B*C+C*A)*s/g2];
  if(E.join()!==F.join())throw Error("uniform formula");
 }
 for(const p of [2n,3n,5n,7n]){
  const vals=E.map(x=>{let k=0;while(x%p===0n){x/=p;k++;}return k;}).filter(x=>x);
  if(vals.join()!==smithP(L,p).join())throw Error([n,h,p,vals].join());
  cases++;nonuniform+=Number(h>=5);
 }
}
console.log({cases,nonuniform});
```
