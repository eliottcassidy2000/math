# The cyclic five-tournament forces a factor of five, but cyclic seven does not

Status: PROVED substitution and finite-exact shell coefficients. Not a solution of Chan–Pak. This extends the [factor-three outer return](erdos-chan-pak-outer-return-mod-three-prime-obstruction.md) and the [ordered-cover observer](hardy-chan-pak-middle-path-cover-observer-dictionary.md) to other shells.

Replace one vertex of the cyclic tournament on five vertices (differences +1,+2) by any nonempty tournament T. Each remaining vertex sees all of T as it saw the replaced vertex. Write P_T(k) for the ordered k-path-cover count, allowing empty paths. The **full** Hamilton count is
```
-5 P_T(1) + 7 P_T(2) + 2 P_T(3).
```
When T has odd order it is divisible by 5. In fact, dividing the count by 5 gives P_T(2)−P_T(1)+2P'_T(2) modulo 5. No prime is possible in this family: the nonnegative formula below gives at least 15. By contrast, **no cyclic seven-tournament** forces 7 on every odd core. A transitive triple already gives 2125 or 2241, neither a multiple of 7.

## Shell coefficient rule and prime test

Fix any marked shell S with at least two vertices. For each permutation of its other vertices, there are gaps between adjacent vertices plus the two exterior gaps. A gap allows a run from T if the preceding vertex points to the mark and the mark points to the succeeding vertex, omitting the nonexistent condition at an exterior end. An interior gap whose original arc points the wrong way requires such a run; if that run is not allowed the permutation contributes nothing. Otherwise an available gap can be populated or left empty. If there are r required and s optional gaps, the contribution to the generating polynomial is z^r(1+z)^s. Sum over permutations to obtain coefficients c_j. A choice of j populated gaps is filled by an ordered j-path cover with no empty paths. By inclusion–exclusion that count is Σ_i (−1)^(j−i) binom(j,i) P_T(i). Thus the shell has a computable integer weight vector w with output Σ_i w_i P_T(i).

For an odd prime p, fold w by reducing its indices mod p to get weights ~w_r. The shell forces p for **every odd core** iff ~w_r=~w_(−r) for each nonzero residue r. Sufficiency follows because the odd-cycle expansion makes P_T an odd integer polynomial for odd T. Necessity needs only transitive odd cores: their polynomials are k^d for positive odd d. These span the odd functions on F_p (interpolate a function and take its odd part); symmetry of the weights is exactly the vanishing condition. This is a criterion for the congruence across all cores, not an exact-count or primality theorem for other shells.

For cyclic five, c=(5,15,13,2) and w=(1,−5,7,2), omitting trailing zeros. The constant-slot term is P_T(0)=0. The two weights at indices 2 and 3 match modulo 5. Taylor expansion P_T(3)=P_T(−2+5) ≡−P_T(2)+5P'_T(2) modulo 25 gives the quotient formula. The c_1 term in the no-empty formula already contributes 15h(T)≥15. For cyclic seven, enumerate the eight skew masks by choosing one direction from each of ±1,±2,±3. The transitive triple gives the two counts above.

## Exact replay (Node)

```js
function coeff(p,S){
 const c=Array(p+1).fill(0n),L=[];
 const dir=(u,v)=>S.includes((v-u+p)%p);
 function rec(m){
  if(L.length===p-1){
   let k=0,o=+dir(0,L[0]) + +dir(L.at(-1),0);
   for(let j=1;j<L.length;j++){
    const [x,y]=L.slice(j-1,j+1),a=dir(x,y),b=dir(x,0)&&dir(0,y);
    if(!a&&!b)return;
    if(!a)k++;else if(b)o++;
   }
   let bin=1n;for(let r=0;r<=o;r++){c[k+r]+=bin;bin=bin*BigInt(o-r)/BigInt(r+1);}
   return;
  }
  for(let i=1;i<p;i++)if(!(m>>i&1)){L.push(i);rec(m|1<<i);L.pop();}
 }
 rec(0);return c;
}
function weights(c){
 const a=Array(c.length).fill(0n);
 for(let k=0;k<c.length;k++){let b=1n;for(let j=0;j<=k;j++){a[k-j]+=((j&1)?-b:b)*c[k];b=b*BigInt(k-j)/BigInt(j+1);}}
 return a;
}
if(String(weights(coeff(5,[1,2])))!=="1,-5,7,2,0,0")throw Error("five");
const got=new Set();
for(let z=0;z<8;z++){const S=[1,2,3].map((x,i)=>(z>>i&1)?7-x:x); const a=weights(coeff(7,S));
 got.add(String(a.reduce((f,x,k)=>f+x*BigInt(k)**3n,0n)));
}
if(String([...got].sort())!=="2125,2241")throw Error("seven");

```

## All marked seven-vertex shells

Of **3,040** rooted seven-vertex tournament types, 317 have h divisible by 7, but only **eight** keep that divisibility under substitution of every odd core. All eight are strong; none has a converse isomorphism fixing its mark. Their four cover weight vectors at indexes 1,2,3,4 (two rooted types each) are:
```
 (−21,  7, 28, 0)    H(singleton)=77
 ( −7,−14, 34, 6)    H(singleton)=91
 ( −7, 35, 14, 0)    H(singleton)=105
 (  7, 42,  0, 0)    H(singleton)=91
```
The second row relies on cancellation rather than termwise divisibility: weights at opposite arguments 3 and 4 are both 6 modulo 7. No shell here forces 49; the singleton counts rule it out. All eight produce composite full counts for every odd core: the no-empty one-slot term alone contributes at least 77.

The replay takes each six-vertex isomorphism class once, then each orbit of mark attachments under its automorphism group. Rooted converse is tested separately. Node:

```js
function perms(L){
 if(!L.length)return [[]];
 return L.flatMap(x=>perms(L.filter(y=>y!==x)).map(p=>[x,...p]));
}
function sweep(p){
 const n=p-1,V=Array.from({length:n},(_,i)=>i),orders=perms(V),edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const seen=new Set(),forced=[],strong=[];
 let types=0,base=0,cand=0;
 for(let mask=0;mask<1<<edges.length;mask++){
  if(seen.has(mask))continue;types++;
  const A=Array.from({length:n},()=>Array(n).fill(false));
  for(let e=0;e<edges.length;e++){const [i,j]=edges[e];A[i][j]=!!(mask>>e&1);A[j][i]=!A[i][j];}
  const aut=[];for(const L of orders){let z=0;for(let e=0;e<edges.length;e++){const [i,j]=edges[e];if(A[L[i]][L[j]])z|=1<<e;}seen.add(z);if(z===mask)aut.push(L);}
  for(let v=0;v<1<<n;v++){
   if(aut.some(L=>L.reduce((w,t,i)=>w+(+(!!(v>>t&1))<<i),0)<v))continue;
   base++;const c=Array(p+1).fill(0);
   for(const L of orders){
    let r=0,s=+!!(v>>L[0]&1)+ +!(v>>L.at(-1)&1),ok=true;
    for(let j=1;j<n;j++){
     const x=L[j-1],y=L[j],b=!(v>>x&1)&&!!(v>>y&1);
     if(!A[x][y]){if(!b){ok=false;break;}r++;}else if(b)s++;
    }
    if(ok){let b=1;for(let j=0;j<=s;j++){c[r+j]+=b;b=b*(s-j)/(j+1);}}
   }
   if(c[1]%p)continue;cand++;
   const w=Array(p).fill(0);
   for(let j=0;j<c.length;j++){let b=1;for(let i=0;i<=j;i++){w[(j-i)%p]+=(i&1?-b:b)*c[j];b=b*(j-i)/(i+1);}}
   if(!w.every((x,i)=>!i||(x-w[p-i])%p===0))continue;
   const row={mask,v,c,w};
   forced.push(row);
   const arc=(i,j)=>i===n?!!(v>>j&1):j===n?!(v>>i&1):A[i][j];
   const reach=(t)=>{const s=new Set([t]);for(let x of s)for(let y=0;y<p;y++)if(arc(x,y))s.add(y);return s.size===p;}
   if(Array.from({length:p},(_,i)=>i).every(reach)){row.self=orders.some(L=>V.every(i=>arc(n,i)!==arc(n,L[i]))&&edges.every(([i,j])=>A[i][j]!==A[L[i]][L[j]]));row.deg=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j!==i&&arc(i,j)).filter(Boolean).length);strong.push(row);}
  }
 }
 return {p,types,base,cand,forced:forced.length,strong:strong.length,first:strong.slice(0,12)};
}
const r=sweep(7);
if(String([r.types,r.base,r.cand,r.forced,r.strong])!=="56,3040,317,8,8")throw Error("census");
if(String(r.first.map(x=>x.c[1]))!=="77,77,91,91,105,105,91,91"||r.first.some(x=>x.self))throw Error("types");
console.log(r);

```
